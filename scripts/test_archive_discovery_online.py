#!/usr/bin/env python3
"""Check live JWST discovery, sampled completeness, target routing, and S3 sizes.

No FITS downloads or authentication prompts. Each case runs in a subprocess
with a hard deadline. A report is written even when queries fail or time out.
"""
import argparse
from datetime import datetime
import inspect
import hashlib
import json
import os
from pathlib import Path
import random
import signal
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parents[1]


def save(path, value):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(value, indent=2, default=str) + "\n")
    temporary.replace(path)


def report(output, results):
    lines = ["# Online JWST discovery tests", "",
             "We check whether mission discovery retains sampled raw exposures and target directories, and whether public AWS locations have usable sizes. No science files are downloaded.", "",
             "| Case | Status | Result |", "| --- | --- | --- |"]
    for result in results:
        detail = result.get("error", result.get("description", "See case summary."))
        if result.get("reference_source"):
            detail = str(detail) + " Reference: " + result["reference_source"]
        lines.append(f"| {result['case']} | {result['status']} | {str(detail).replace('|', '/').replace(chr(10), ' ')} |")
    lines += ["", "Each case directory contains its own summary and log; successful queries also save ECSV tables and filename differences.", "",
              "Limits: CAOM comparisons use a reproducible observation sample, not a full-program completeness audit. Timings may include library/server caches. Size checks use HEAD requests on a small sample; transfer integrity and proprietary authentication are not tested. Cases that use CAOM fallback do not validate the production mission fast path. Missing sizes or untested cases prevent an overall pass."]
    (output / "report.md").write_text("\n".join(lines) + "\n")
    save(output / "summary.json", results)


def worker(args):
    sys.path.insert(0, str(REPO / "src"))
    from unittest.mock import patch
    import numpy as np
    import astroquery
    from astropy.table import Table, vstack
    from astroquery.mast.observations import ObservationsClass
    from nirspec_ninja.archive import discovery
    from nirspec_ninja.archive import MAST_download_PID as pid
    from nirspec_ninja.archive import MAST_query_large_nirspec_datasets as science

    out = args.output
    result = {"case": args.worker, "status": "running",
              "python": sys.executable, "astroquery": astroquery.__version__}
    started = time.monotonic()

    def checkpoint():
        result["elapsed_seconds"] = time.monotonic() - started
        save(out / "summary.json", result)

    checkpoint()
    try:
        if args.worker == "science":
            print("Checking the active science query and mission pagination.", flush=True)
            begin = time.monotonic()
            rows = science.query_jwst_exposures(science.mission_query_criteria())
            result["query_seconds"] = time.monotonic() - begin
            rows.write(out / "science_all.ecsv")
            selected = science.select_exposures(rows)
            products = science.exposures_to_products(selected)
            if science.EXCLUDE_MIRROR_GRATING:
                products = science.exclude_mirror_products(products)
            products.write(out / "science_selected.ecsv")
            result.update(exposures=len(rows), selected_files=len(products))
            if not len(products):
                raise RuntimeError("Science selection is empty; no online validation possible.")
            result.update(status="pass", description=f"{len(rows)} exposures retrieved; {len(products)} selected files.")
            checkpoint()
            return

        source = inspect.getsource(ObservationsClass.get_product_list_async)
        if "extract_func=list" not in source:
            raise RuntimeError("The sampled CAOM reference requires Tess's astroquery pagination patch.")
        program, instrument = args.worker.split(":", 1)
        program = int(program)
        client = ObservationsClass()
        criteria = pid.observation_query_criteria(program, instrument)
        criteria["dataRights"] = "PUBLIC"
        print(f"Querying public CAOM observations: {criteria}", flush=True)
        begin = time.monotonic()
        observations = client.query_criteria(**criteria)
        result["caom_observation_seconds"] = time.monotonic() - begin
        observations.write(out / "caom_observations.ecsv")
        result["caom_observations"] = len(observations)
        if not len(observations):
            result.update(status="untested", description="No public observations for this PID/instrument.")
            checkpoint()
            return
        checkpoint()

        # Run production discovery, intercepting only the potentially thousands
        # of size HEAD requests. Real size checks are performed below.
        print("Testing production public PID discovery and target assignment.", flush=True)
        begin = time.monotonic()
        with patch.object(discovery, "add_cloud_locations_and_sizes", side_effect=lambda table: table):
            production = pid.public_mission_products(program, instrument, observations)
        result["production_discovery_seconds"] = time.monotonic() - begin
        result["production_route"] = "caom_fallback" if production is None else "mission"
        if production is not None:
            production.write(out / "production_mission_products.ecsv")
            candidates = production
        else:
            # Still check the live shared query and filename conversion, but
            # explicitly report that the production target mapping fell back.
            print("Production selected CAOM fallback; testing shared discovery separately.", flush=True)
            begin = time.monotonic()
            rows = discovery.query_program_exposures(program, instrument, page_size=100)
            result["shared_mission_query_seconds"] = time.monotonic() - begin
            rows.write(out / "mission_all.ecsv")
            prefix = {"nirspec": "NRS", "miri": "MIR", "nircam": "NRC", "niriss": "NIS"}.get(instrument.lower())
            if prefix:
                rows = rows[np.asarray([str(x).upper().startswith(prefix) for x in rows["exp_type"]], dtype=bool)]
            candidates = discovery.exposures_to_products(rows)
            candidates.write(out / "shared_mission_products.ecsv")
        mission_names = set(map(str, candidates["productFilename"]))
        result["mission_unique_files"] = len(mission_names)
        checkpoint()

        # Small batches avoid the known high fan-out and long requests of the
        # original 100-observation batches. Save sample before product requests.
        indices = sorted(random.Random(20261218).sample(
            range(len(observations)), min(args.sample_observations, len(observations))))
        reference_folder = None
        if args.reference_run:
            folders = sorted(args.reference_run.glob(f"*_{program}_{instrument}"))
            if len(folders) != 1:
                raise RuntimeError("Cannot identify a unique saved CAOM case")
            reference_folder = folders[0]
            if not list(reference_folder.glob("reference_*.ecsv")):
                raise RuntimeError("The reference case has no completed CAOM batches")
            sample = Table.read(reference_folder / "caom_sample.ecsv")
            result["reference_source"] = str(reference_folder)
        else:
            sample = observations[indices]
            result["reference_source"] = "live CAOM"
        sample.write(out / "caom_sample.ecsv")
        result["sample_observations"] = len(sample)
        result["completed_product_batches"] = 0
        names = set()
        directory_mismatches = []
        mapped = {} if production is None else {
            str(row["productFilename"]): pid.safe_target_directory_name(str(row["target_name"]))
            for row in production}
        begin = time.monotonic()
        batches = (sorted(reference_folder.glob("reference_*.ecsv")) if reference_folder
                   else list(pid.table_chunks(sample, 2)))
        for batch_number, batch in enumerate(batches, 1):
            if reference_folder:
                print(f"Reading saved CAOM reference: {batch}", flush=True)
                products = Table.read(batch)
                if "target_name" not in products.colnames:
                    raise RuntimeError("Saved CAOM reference lacks target names")
            else:
                print(f"Fetching CAOM reference batch {batch_number} (at most 2 observations).", flush=True)
                products = client.get_product_list(batch)
            products = pid.select_raw_fits(products)
            if "dataRights" in products.colnames:
                products = products[np.asarray([str(x).upper() == "PUBLIC" for x in products["dataRights"]], dtype=bool)]
            if len(products):
                if not reference_folder:
                    products = pid.add_target_names(products, observations)
                products.write(out / f"reference_{batch_number:02d}.ecsv")
                for row in products:
                    filename = str(row["productFilename"])
                    names.add(filename)
                    target = pid.safe_target_directory_name(str(row["target_name"]))
                    if filename in mapped and mapped[filename] != target:
                        directory_mismatches.append({"filename": filename, "caom": target, "mission": mapped[filename]})
            result.update(completed_product_batches=batch_number,
                          reference_unique_files=len(names),
                          missing_from_mission=sorted(names-mission_names),
                          target_directory_mismatches=directory_mismatches)
            checkpoint()
        result["sample_product_seconds"] = time.monotonic() - begin
        (out / "missing_from_mission.txt").write_text("".join(x+"\n" for x in sorted(names-mission_names)))
        if not names:
            result.update(status="untested", description="Sample returned no public UNCAL reference files.")
            checkpoint()
            return

        print("Checking sampled AWS paths and sizes (HEAD only).", flush=True)
        # Prefer files shared with the CAOM reference to independently validate
        # the filenames, and spread checks across detector/mode combinations.
        chosen = []
        keys = set()
        for index, row in enumerate(candidates):
            if str(row["productFilename"]) not in names:
                continue
            key = (str(row["exp_type"]), str(row["productFilename"]).split("_")[-2])
            if key not in keys:
                chosen.append(index)
                keys.add(key)
            if len(chosen) >= args.head_files:
                break
        checked = discovery.add_cloud_locations_and_sizes(candidates[chosen], workers=3)
        checked.write(out / "aws_head_checks.ecsv")
        missing_sizes = [str(row["productFilename"]) for row in checked
                         if np.ma.is_masked(row["size"]) or int(row["size"]) <= 0]
        result.update(aws_files_checked=len(checked), missing_aws_sizes=missing_sizes)
        failures = bool(names-mission_names or directory_mismatches or missing_sizes)
        result["status"] = "fail" if failures else "pass"
        if (not len(checked) or production is None) and not failures:
            result["status"] = "untested"
        result["description"] = (f"Route: {result['production_route']}; {len(mission_names)} mission files; "
                                 f"{len(names)} sampled reference files; {len(names-mission_names)} missing; "
                                 f"{len(directory_mismatches)} directory mismatches; {len(checked)} AWS HEAD checks.")
        checkpoint()
    except Exception as error:
        result.update(status="error", error=repr(error))
        checkpoint()
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", action="append", help="PID:instrument; repeat to choose cases (default: 4125:nirspec, 3843:nirspec)")
    parser.add_argument("--minutes", type=float, default=50, help="overall deadline, at most 50 minutes")
    parser.add_argument("--case-minutes", type=float, default=12)
    parser.add_argument("--sample-observations", type=int, default=6)
    parser.add_argument("--head-files", type=int, default=3)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--reference-run", type=Path, help="reuse saved CAOM reference batches from a previous run; mission queries remain live")
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.reference_run:
        args.reference_run = args.reference_run.expanduser().resolve()
        if not args.reference_run.is_dir():
            parser.error("Reference-run directory does not exist")
    if not 0 < args.minutes <= 50 or args.case_minutes <= 0:
        parser.error("Use 0 < --minutes <= 50 and positive --case-minutes")
    if args.sample_observations <= 0 or args.head_files <= 0:
        parser.error("Sample and HEAD counts must be positive")
    if args.worker:
        worker(args)
        return
    cases = args.case or ["4125:nirspec", "3843:nirspec"]
    for case in cases:
        parts = case.split(":")
        if len(parts) != 2 or not parts[0].isdigit() or int(parts[0]) <= 0 or parts[1].lower() not in {"nirspec", "miri", "nircam", "niriss", "all"}:
            parser.error("Each --case must be PID:nirspec, PID:miri, PID:nircam, PID:niriss, or PID:all")
    output = (args.output or REPO / "run_metrics" / ("online_discovery_"+datetime.now().strftime("%Y%m%dT%H%M%S"))).resolve()
    output.mkdir(parents=True, exist_ok=False)
    sources = [Path(__file__).resolve(),
               REPO / "src/nirspec_ninja/archive/discovery.py",
               REPO / "src/nirspec_ninja/archive/MAST_download_PID.py",
               REPO / "src/nirspec_ninja/archive/MAST_query_large_nirspec_datasets.py"]
    save(output / "code_versions.json", {
        str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in sources})
    print(f"Results: {output}", flush=True)
    results = []
    report(output, results)
    deadline = time.monotonic()+args.minutes*60
    for index, case in enumerate(["science"]+cases):
        folder = output / f"{index:02d}_{case.replace(':', '_')}"
        folder.mkdir()
        remaining = deadline-time.monotonic()
        if remaining <= 0:
            results.append({"case": case, "status": "untested", "error": "Overall deadline reached"})
            report(output, results)
            continue
        command = [sys.executable, "-u", str(Path(__file__).resolve()), "--worker", case,
                   "--output", str(folder), "--sample-observations", str(args.sample_observations),
                   "--head-files", str(args.head_files)]
        if args.reference_run:
            command += ["--reference-run", str(args.reference_run)]
        print(f"Starting {case}; limit {min(remaining/60, args.case_minutes):.1f} minutes", flush=True)
        with (folder / "run.log").open("w") as log:
            process = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
            case_deadline = min(deadline, time.monotonic()+args.case_minutes*60)
            stopped = None
            try:
                while process.poll() is None:
                    wait = case_deadline-time.monotonic()
                    if wait <= 0:
                        raise subprocess.TimeoutExpired(command, args.case_minutes*60)
                    try:
                        process.wait(timeout=min(30, wait))
                    except subprocess.TimeoutExpired:
                        print(f"{case}: still running; see {folder / 'run.log'}", flush=True)
            except (subprocess.TimeoutExpired, KeyboardInterrupt) as error:
                os.killpg(process.pid, signal.SIGKILL)
                process.wait()
                stopped = "Interrupted" if isinstance(error, KeyboardInterrupt) else "Case deadline reached"
        summary = folder / "summary.json"
        result = json.loads(summary.read_text()) if summary.exists() else {"case": case}
        if stopped:
            result.update(status="timeout", error=stopped)
        elif process.returncode and result.get("status") not in {"fail", "error"}:
            result.update(status="error", error=f"Worker exited {process.returncode}; see run.log")
        save(summary, result)
        results.append(result)
        report(output, results)
        print(f"{case}: {result['status']}", flush=True)
        if stopped == "Interrupted":
            return 130
    print(f"Report: {output / 'report.md'}", flush=True)
    return 0 if all(x.get("status") == "pass" for x in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
