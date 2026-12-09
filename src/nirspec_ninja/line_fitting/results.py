"""Load batch line measurements as source-ID-keyed pandas DataFrames."""
import json
from pathlib import Path

import pandas as pd


def load_line_results(output):
    """Read a batch manifest and its tables, preserving assessment source IDs.

    Incomplete or failed batches raise rather than silently omit sources.
    Flux column names and units are those of ``FitResult.flux_table``.
    """
    output = Path(output)
    manifest = json.loads((output / 'manifest.json').read_text())
    records = manifest['sources']
    failed = [r['source'] for r in records if r['status'] != 'ok']
    if failed:
        raise ValueError(f'Batch has unfinished or failed sources: {failed}')
    tables = {}
    for record in records:
        source = record['source']
        if source in tables:
            raise ValueError(f'Duplicate source ID: {source}')
        table = pd.read_csv(output / record['line_measurements'])
        table.attrs.update(source=source, flux_unit='erg s^-1 cm^-2',
                           fit_summary=json.loads((output / source / 'fit_summary.json').read_text()))
        tables[source] = table
    return tables
