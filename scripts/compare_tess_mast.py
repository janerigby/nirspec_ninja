#!/usr/bin/env python3
"""Compare NIRSpec exposure discovery; never download science files.

Run with the patched astroquery. A supervising process enforces a 50-minute
wall-clock limit, including stuck network requests. Results go to a new folder.
"""
import argparse
import concurrent.futures
import importlib.util
import inspect
import json
import os
from pathlib import Path
import random
import re
import signal
import subprocess
import sys
import time
from datetime import datetime


REPO = Path(__file__).resolve().parents[1]
DEFAULT_TESS = REPO.parents[1] / "Temp/Tess/review/nirspec_ninja"
REL = Path("src/nirspec_ninja/archive/MAST_query_large_nirspec_datasets.py")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def group(value):
    # CAOM combined observations use jwPPPPP-oOOO; exposures use jwPPPPPOOO.
    match = re.search(r"jw(\d{5})(?:-o)?(\d{3})", str(value))
    return (int(match[1]), int(match[2])) if match else None


def write_report(out, summary):
    batches = summary.get("batch_results", [])
    successes = [b for b in batches if "files" in b]
    reference = set().union(*(set(b["files"]) for b in successes))
    missing = set().union(*(set(b["missing_from_mission"]) for b in successes))
    lines = ["# Tess mission-search comparison", "",
             "We compare raw-exposure discovery speed and sampled completeness without downloading science files.", "",
             f"Run status: **{summary.get('status', 'unknown')}**.", ""]
    if "mission_seconds" in summary:
        lines.append(f"Tess mission discovery: {summary['mission_seconds']:.1f} seconds; {summary['mission_files']:,} unique files.")
    if "original_query_selection_seconds" in summary:
        lines.append(f"Original CAOM query and observation selection: {summary['original_query_selection_seconds']:.1f} seconds. This excludes product retrieval.")
    lines.extend(["", f"Product batches completed: {len(successes)} of {len(summary.get('sample', []))}; failed: {len(batches)-len(successes)}."])
    if successes:
        lines.append(f"Sampled reference: {len(reference)} unique files; {len(missing)} missing from Tess's selection.")
    else:
        lines.append("No product batches completed, so filename completeness has not been tested.")
    if "sample_product_wall_seconds" in summary:
        lines.append(f"Sample product requests elapsed: {summary['sample_product_wall_seconds']:.1f} seconds.")
    groups = summary.get("groups", {})
    if groups:
        lines.extend(["", f"Program/observation groups: original {groups['original']}, mission {groups['mission']}.",
                      f"Original-only groups: {groups['original_only']}",
                      f"Mission-only groups: {groups['mission_only']}"])
    if summary.get("unparsed_original_observations"):
        lines.append(f"CAOM identifiers not assignable to one observation: {summary['unparsed_original_observations']}; excluded from the group comparison.")
    if "error" in summary:
        lines.extend(["", f"Failure: {summary['error']}"])
    for batch in batches:
        if "error" in batch:
            lines.append(f"Batch {batch['batch']}: {batch['error']}")
    lines.extend(["", "**Conclusion:** " + ("Comparison incomplete; no completeness pass can be inferred." if summary.get("status") != "completed" else summary.get("assessment", "Review saved results.")), "",
                  "Limits: the full original product discovery was not run. Observation-query timing alone is not a full-workflow speed comparison. Different metadata and exposure-time aggregation can change selection. Addition candidates and HEAD checks do not establish scientific equivalence. S3 size lookups are excluded."])
    (out / "report.md").write_text("\n\n".join(lines)+"\n")


def refresh_report(out):
    """Recover a report and correct group parsing from existing local results."""
    from astropy.table import Table
    summary = json.loads((out / "summary.json").read_text())
    old_path = out / "original_selected_observations.ecsv"
    new_path = out / "mission_selected.ecsv"
    if old_path.exists() and new_path.exists():
        old = Table.read(old_path)
        new = Table.read(new_path)
        old_groups = {group(x) for x in old["obs_id"]} - {None}
        new_groups = {(int(p), int(o)) for p, o in zip(new["program"], new["observtn"])}
        summary["groups"] = {"original": len(old_groups), "mission": len(new_groups),
                             "original_only": sorted(old_groups-new_groups),
                             "mission_only": sorted(new_groups-old_groups)}
        summary["unparsed_original_observations"] = sum(group(x) is None for x in old["obs_id"])
        (out / "summary.json").write_text(json.dumps(summary, indent=2))
    write_report(out, summary)


def worker(args):
    sys.path.insert(0, str(REPO / "src"))
    import astroquery
    import numpy as np
    from astropy.table import Table
    from astroquery.mast.observations import ObservationsClass

    out = args.output
    summary = {"status": "running", "astroquery": astroquery.__version__,
               "astroquery_location": astroquery.__file__}

    def save():
        temp = out / "summary.tmp"
        temp.write_text(json.dumps(summary, indent=2, default=str))
        temp.replace(out / "summary.json")
        write_report(out, summary)

    def log(message):
        print(f"{datetime.now().isoformat(timespec='seconds')} {message}", flush=True)

    save()
    try:
        source = inspect.getsource(ObservationsClass.get_product_list_async)
        if "extract_func=list" not in source:
            raise RuntimeError("Install Tess's astroquery pagination patch first.")
        old = load("original_query", (REPO / REL).with_name("MAST_query_large_nirspec_datasets_obsolete.py"))
        new = load("tess_query", args.tess / REL)
        settings = ["myfilter_grating_combo", "minexptime", "earliest_release_time",
                    "mingal_lat", "TARGET_TYPE", "EXCLUDE_MIRROR_GRATING"]
        for key in settings:
            setattr(new, key, getattr(old, key))
        summary["settings"] = {key: getattr(old, key) for key in settings}
        summary["exposure_time_scope"] = new.EXPOSURE_TIME_SCOPE
        save()
        log("Running full JWST mission query (no file-size lookups).")
        started = time.monotonic()
        exposures = new.query_jwst_exposures(new.mission_query_criteria())
        exposures.write(out / "mission_all.ecsv")
        selected = new.select_exposures(exposures)
        products = new.exposures_to_products(selected)
        products = new.filter_level1_uncal_products(products)
        if new.EXCLUDE_MIRROR_GRATING:
            products = new.exclude_mirror_products(products)
        summary["mission_seconds"] = time.monotonic() - started
        products.write(out / "mission_selected.ecsv")
        mission_names = set(map(str, products["productFilename"]))
        summary.update(mission_rows=len(exposures), mission_files=len(mission_names),
                       mission_duplicate_filenames=len(products) - len(mission_names))
        save()

        # Execute the original selection itself, stopping before product fetching.
        captured = {}

        class SelectionCaptured(Exception):
            pass

        def capture(observations, workers):
            captured["observations"] = observations.copy()
            raise SelectionCaptured()

        old.get_product_list_in_chunks = capture
        log("Running original CAOM query and science selection.")
        started = time.monotonic()
        try:
            old._query_and_select_products(2)
        except SelectionCaptured:
            pass
        if "observations" not in captured:
            raise RuntimeError("Original selection is empty; no paired sample is possible.")
        observations = captured["observations"]
        summary["original_query_selection_seconds"] = time.monotonic() - started
        observations.write(out / "original_selected_observations.ecsv")
        old_groups = {group(x) for x in observations["obs_id"]} - {None}
        summary["unparsed_original_observations"] = sum(group(x) is None for x in observations["obs_id"])
        new_groups = {(int(p), int(o)) for p, o in zip(selected["program"], selected["observtn"])}
        summary["groups"] = {"original": len(old_groups), "mission": len(new_groups),
                             "original_only": sorted(old_groups - new_groups),
                             "mission_only": sorted(new_groups - old_groups)}

        batches = list(old.chunks(observations, 100))
        rng = random.Random(20261218)
        chosen = rng.sample(range(len(batches)), min(6, len(batches)))
        reasons = {i: "seeded random" for i in chosen}

        def add_best(label, score):
            candidates = [i for i in range(len(batches)) if i not in reasons]
            if candidates:
                index = max(candidates, key=lambda i: score(batches[i]))
                chosen.append(index)
                reasons[index] = label

        add_best("IFU coverage", lambda b: sum("IFU" in str(x).upper() for x in b["instrument_name"]))
        add_best("CAOM moving targets", lambda b: sum(bool(x) for x in b["mtFlag"]))
        add_best("near exposure-time boundary", lambda b: -min(abs(float(x)-old.minexptime) for x in b["t_exptime"]))
        add_best("dense MSA", lambda b: sum("MSA" in str(x).upper() for x in b["instrument_name"]))
        add_best("selection discrepancies", lambda b: sum(group(x) in old_groups-new_groups for x in b["obs_id"]))
        # Historical batch number is diagnostic only: live ordering may differ.
        if len(chosen) < min(12, len(batches)):
            index = 540 if len(batches) > 540 and 540 not in reasons else next(i for i in range(len(batches)) if i not in reasons)
            chosen.append(index)
            reasons[index] = "historical batch 541 / remaining coverage"
        summary["sample"] = [{"batch": i+1, "reason": reasons[i], "observations": len(batches[i])} for i in chosen]
        summary["batch_results"] = []
        save()
        Table(rows=[(i+1, reasons[i], str(row["obsid"]), str(row["obs_id"]))
                    for i in chosen for row in batches[i]],
              names=["batch", "reason", "obsid", "obs_id"]).write(out / "sample.ecsv")

        def filtered(table):
            if "prism" in old.myfilter_grating_combo.lower():
                table = table[["nrs1" in str(x).lower() for x in table["obs_id"]]]
            table = old.filter_level1_uncal_products(table)
            return old.exclude_mirror_products(table) if old.EXCLUDE_MIRROR_GRATING else table

        def fetch(index):
            start = time.monotonic()
            client = ObservationsClass()
            responses = client.get_product_list_async(batches[index])
            table = client._parse_result(responses)
            files = set(map(str, filtered(table)["productFilename"]))
            first = set(map(str, filtered(client._parse_result(responses[:1]))["productFilename"]))
            return {"batch": index+1, "seconds": time.monotonic()-start,
                    "rows": len(table), "pages": len(responses), "files": sorted(files),
                    "missing_from_mission": sorted(files-mission_names),
                    "lost_using_first_page": sorted(files-first)}

        log(f"Fetching {len(chosen)} original batches with two workers.")
        start = time.monotonic()
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
            pending = {pool.submit(fetch, i): i for i in chosen}
            for future in concurrent.futures.as_completed(pending):
                try:
                    result = future.result()
                except Exception as error:
                    summary["batch_results"].append({"batch": pending[future]+1, "error": repr(error)})
                    save()
                    log(f"Batch {pending[future]+1} failed: {error}")
                    continue
                summary["batch_results"].append(result)
                save()
                log(f"Batch {result['batch']}: {result['rows']} rows, {len(result['files'])} files; {len(result['missing_from_mission'])} missing from mission selection.")
        summary["sample_product_wall_seconds"] = time.monotonic()-start
        reference = set().union(*(set(x["files"]) for x in summary["batch_results"] if "files" in x))
        summary["reference_unique_files"] = len(reference)
        summary["missing_from_mission"] = sorted(reference-mission_names)
        # Mission-only filenames within sampled groups are candidates, not proven
        # additions: only some CAOM source observations in each group were sampled.
        sampled_groups = {group(x) for i in chosen for x in batches[i]["obs_id"]} - {None}
        candidates = sorted(x for x in mission_names-reference if group(x) in sampled_groups or group(x) in new_groups-old_groups)
        (out / "mission_addition_candidates.json").write_text(json.dumps(candidates, indent=2))
        summary["addition_candidate_count"] = len(candidates)
        summary["addition_checks"] = []
        import requests
        import hashlib
        candidates.sort(key=lambda x: (group(x) != (1124, 4), group(x) != (1124, 5), hashlib.sha256(x.encode()).hexdigest()))
        for filename in candidates[:20]:
            url = "https://mast.stsci.edu/api/v0.1/Download/file"
            try:
                response = requests.head(url, params={"uri": "mast:JWST/product/"+filename}, timeout=20, allow_redirects=True)
                check = {"filename": filename, "http_status": response.status_code,
                         "bytes": response.headers.get("Content-Length")}
            except requests.RequestException as error:
                check = {"filename": filename, "error": str(error)}
            summary["addition_checks"].append(check)
            save()
        summary["status"] = "incomplete" if any("error" in b for b in summary["batch_results"]) else "completed"
        summary["assessment"] = ("Unexplained missing reference files require investigation." if reference-mission_names else "No missing reference files in the sampled batches; scientific equivalence of additions still requires review.")
        save()
        report = ["# Tess mission-search comparison", "",
                  "We compare raw-exposure discovery speed and sampled completeness without downloading science files.", "",
                  f"Mission discovery: {summary['mission_seconds']:.1f} s; {len(mission_names)} unique files.",
                  f"Original query/selection: {summary['original_query_selection_seconds']:.1f} s.",
                  f"Original {len(chosen)}-batch product retrieval (2 workers): {summary['sample_product_wall_seconds']:.1f} s.",
                  f"Reference sample: {len(reference)} unique files; {len(reference-mission_names)} missing from mission selection.",
                  f"Program/observation groups: original {len(old_groups)}, mission {len(new_groups)}.", "",
                  summary["assessment"], "",
                  "Limits: full original product discovery was not run. Sample timing is not a full-run benchmark. Addition candidates and HEAD checks do not establish scientific equivalence. Different metadata and observation-level exposure-time aggregation can change selection. S3 size lookup time is excluded. See summary.json and saved ECSV tables for details."]
        (out / "report.md").write_text("\n\n".join(report)+"\n")
        write_report(out, summary)
        log("Completed. " + summary["assessment"])
    except Exception as error:
        summary.update(status="failed", error=repr(error))
        save()
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tess", type=Path, default=DEFAULT_TESS)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--minutes", type=float, default=50)
    parser.add_argument("--report-only", type=Path, help="write a report from an existing run; no network requests")
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.report_only:
        refresh_report(args.report_only.resolve())
        print(args.report_only.resolve() / "report.md")
        return
    if not 0 < args.minutes <= 50:
        parser.error("--minutes must be greater than zero and at most 50")
    if args.worker:
        worker(args)
        return
    if not (args.tess / REL).is_file():
        parser.error(f"Tess source not found: {args.tess / REL}")
    args.output = (args.output or REPO / "run_metrics" / ("tess_comparison_"+datetime.now().strftime("%Y%m%dT%H%M%S"))).resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    print(f"Results: {args.output}", flush=True)
    command = [sys.executable, str(Path(__file__).resolve()), "--worker", "--tess", str(args.tess.resolve()), "--output", str(args.output)]
    with (args.output / "run.log").open("w") as logfile:
        process = subprocess.Popen(command, stdout=logfile, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            started = time.monotonic()
            while process.poll() is None:
                remaining = args.minutes*60 - (time.monotonic()-started)
                if remaining <= 0:
                    raise subprocess.TimeoutExpired(command, args.minutes*60)
                try:
                    process.wait(timeout=min(30, remaining))
                except subprocess.TimeoutExpired:
                    print(f"Still running ({(time.monotonic()-started)/60:.1f} min); progress in {args.output / 'run.log'}", flush=True)
        except (subprocess.TimeoutExpired, KeyboardInterrupt) as error:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            (args.output / "INCOMPLETE.txt").write_text("Deadline reached or interrupted. Saved results are partial; no pass can be inferred.\n")
            summary_path = args.output / "summary.json"
            if summary_path.exists():
                summary = json.loads(summary_path.read_text())
                summary.update(status="incomplete", error="Deadline reached or interrupted")
                summary_path.write_text(json.dumps(summary, indent=2))
                write_report(args.output, summary)
            print("Stopped; results are incomplete.", flush=True)
            sys.exit(124 if isinstance(error, subprocess.TimeoutExpired) else 130)
    print((args.output / "run.log").read_text())
    print(f"Results: {args.output}")
    sys.exit(process.returncode)


if __name__ == "__main__":
    main()
