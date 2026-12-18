"""JWST exposure discovery shared by science-sample and program downloads.

Scientific cuts and directory policies remain in the calling tools.
"""
from concurrent.futures import ThreadPoolExecutor
import time

import numpy as np
import requests
from astropy.table import Table, vstack
from astroquery.mast import MastMissions
from astroquery.mast.utils import get_cloud_paths

MISSION_COLUMNS = ['fileSetName', 'detector', 'exp_type', 'filter', 'nirspec_grating', 'effexptm', 'targ_ra', 'targ_dec', 'targtype', 'publicReleaseDate', 'program', 'observtn']
MISSION_QUERY_PAGE_SIZE = 5000
PRODUCT_QUERY_WORKERS = 8
S3_PUBLIC_BUCKET = "stpubdata"


def query_jwst_exposures(criteria, client=None, *, columns=None, page_size=MISSION_QUERY_PAGE_SIZE):
    """Return every matching exposure, paging until MAST's count is reached."""
    if page_size <= 0:
        raise ValueError("Mission page size must be positive")
    columns = MISSION_COLUMNS if columns is None else columns
    client = client or MastMissions(mission="jwst")
    expected = int(client.query_criteria(count_only=True, **criteria))
    pages = []
    offset = 0
    while offset < expected:
        page = client.query_criteria(
            limit=page_size, offset=offset,
            select_cols=columns, sort_by=["fileSetName", "detector"], **criteria
        )
        if not len(page):
            break
        pages.append(page)
        offset += len(page)
    exposures = (vstack(pages, metadata_conflicts="silent") if pages
                 else Table(names=columns))
    if len(exposures) != expected:
        raise RuntimeError(
            f"MAST reported {expected:,} matching exposures but returned "
            f"{len(exposures):,}; refusing to continue with a partial selection"
        )
    if "detector" in exposures.colnames:
        keys = list(zip(map(str, exposures["fileSetName"]), map(str, exposures["detector"])))
        if len(keys) != len(set(keys)):
            raise RuntimeError("Duplicate exposure/detector rows; refusing a potentially partial selection")
    return exposures



INSTRUMENT_DETECTORS = {
    "NIRSPEC": ("NRS1", "NRS2"),
    "MIRI": ("MIRIMAGE", "MIRIFUSHORT", "MIRIFULONG"),
    "NIRCAM": tuple(f"NRC{a}{b}" for a in "AB" for b in ("1", "2", "3", "4", "LONG")),
    "NIRISS": ("NIS",),
    "FGS": ("GUIDER1", "GUIDER2"),
}


def query_detector_exposures(criteria, detectors, client=None, *, columns=None,
                             page_size=MISSION_QUERY_PAGE_SIZE):
    # Unfiltered mission results can collapse detectors into one fileset row.
    # Query every detector separately; only use records actually returned.
    detectors = tuple(dict.fromkeys(str(x).upper() for x in detectors))
    if not detectors or "detector" in criteria:
        raise ValueError("Supply detectors separately from query criteria")
    columns = MISSION_COLUMNS if columns is None else columns
    if not {"fileSetName", "detector"} <= set(columns):
        raise ValueError("Detector queries require fileSetName and detector columns")
    client = client or MastMissions(mission="jwst")
    tables = []
    for detector in detectors:
        table = query_jwst_exposures(
            dict(criteria, detector=detector), client=client,
            columns=columns, page_size=page_size)
        if any(str(x).strip().upper() != detector for x in table["detector"]):
            raise RuntimeError(f"MAST returned a different detector for {detector}")
        if len(table):
            tables.append(table)
    return vstack(tables, metadata_conflicts="silent") if tables else Table(names=columns)


def query_program_exposures(program, instrument, *, page_size=MISSION_QUERY_PAGE_SIZE):
    name = instrument.strip().upper()
    if name == "ALL":
        detectors = tuple(d for group in INSTRUMENT_DETECTORS.values() for d in group)
    else:
        detectors = INSTRUMENT_DETECTORS[name]
    return query_detector_exposures(
        {"program": str(program), "productLevel": "1b", "access": "PUBLIC"}, detectors,
        columns=["fileSetName", "detector", "exp_type", "program", "observtn", "targprop", "targname"],
        page_size=page_size)


def exposures_to_products(exposures):
    """Build the product table used by the download and manifest code."""
    detectors = [str(value).strip().lower() for value in exposures["detector"]]
    obs_ids = [f"{name}_{detector}" for name, detector
               in zip(exposures["fileSetName"], detectors)]
    filenames = [f"{obs_id}_uncal.fits" for obs_id in obs_ids]
    products = Table({
        "productFilename": filenames,
        "dataURI": [f"mast:JWST/product/{name}" for name in filenames],
        "obs_id": obs_ids,
        "obs_collection": ["JWST"] * len(filenames),
        "calib_level": [1] * len(filenames),
        "productSubGroupDescription": ["UNCAL"] * len(filenames),
    })
    if {"filter", "nirspec_grating"} <= set(exposures.colnames):
        products["filters"] = [f"{f};{g}" for f, g in zip(exposures["filter"], exposures["nirspec_grating"])]
    for column in ("exp_type", "effexptm", "targtype", "targ_ra", "targ_dec",
                   "publicReleaseDate", "program", "observtn"):
        if column in exposures.colnames:
            products[column] = exposures[column]
    return products


def _head_size(url):
    """Return the byte size of one public S3 object, or None."""
    for attempt in range(3):
        try:
            response = requests.head(url, timeout=60)
            if response.status_code == 200:
                return int(response.headers["Content-Length"])
            if response.status_code in {403, 404}:
                return None
        except (requests.RequestException, KeyError, ValueError):
            pass
        time.sleep(2 ** attempt)
    return None


def add_cloud_locations_and_sizes(products, workers=PRODUCT_QUERY_WORKERS, *,
                                  path_lookup=None, head_size=None,
                                  bucket=S3_PUBLIC_BUCKET, log=print):
    """Add s3_uri and size columns using MAST path lookup and S3 HEAD requests."""
    if workers <= 0:
        raise ValueError("Size-lookup worker count must be positive")
    path_lookup = path_lookup or get_cloud_paths
    head_size = head_size or _head_size
    paths = path_lookup(list(products["dataURI"]), verbose=False)
    if len(paths) != len(products):
        raise RuntimeError("Cloud path count does not match the selected files")
    products["s3_uri"] = [f"s3://{bucket}/{path}" if path else ""
                          for path in paths]
    urls = [f"https://{bucket}.s3.amazonaws.com/{path}" if path else None
            for path in paths]
    sizes = [None] * len(urls)
    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {executor.submit(head_size, url): index
                   for index, url in enumerate(urls) if url}
        for future in futures:
            sizes[futures[future]] = future.result()
    missing = sum(size is None for size in sizes)
    if missing:
        log(f"Warning: no S3 size for {missing:,} of {len(sizes):,} files; "
            "restart scans will accept any non-empty local copy of those files")
    products["size"] = np.ma.MaskedArray(
        [size or 0 for size in sizes], mask=[size is None for size in sizes],
        dtype=np.int64)
    return products
