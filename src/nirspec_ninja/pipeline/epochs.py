"""Header-based observing sequences and explicit, inspectable background epochs."""
from collections import defaultdict
from datetime import date, datetime
from pathlib import Path
import csv

from astropy.io import fits
from astropy.time import Time


def plan_epochs(files, assignments=None, *, headers=None):
    """Group observing sequences by gaps greater than two days per configuration.

    Legacy date assignments may label episodes but cannot join separate episodes
    or split a contemporaneous episode. Midnight does not define a boundary.
    """
    assignments = assignments or {}
    sequences = defaultdict(list)
    for filename in files:
        path = str(Path(filename).resolve())
        h = headers[path] if headers is not None else fits.getheader(path)
        try:
            key = '/'.join(str(h[k]).zfill(n) for k, n in
                           (('PROGRAM', 5), ('OBSERVTN', 3), ('VISIT', 3)))
            start = float(h['EXPSTART'])
            end = float(h['EXPEND'])
            if not end > start:
                raise ValueError('EXPEND must exceed EXPSTART')
            configuration = (str(h['GRATING']).upper(), str(h['FILTER']).upper())
            # Validate DATE-OBS too; use EXPSTART to retain full precision.
            observed_date = date.fromisoformat(h['DATE-OBS'])
            if Time(start, format='mjd').isot[:10] != observed_date.isoformat():
                raise ValueError('DATE-OBS disagrees with EXPSTART')
        except (KeyError, ValueError) as error:
            raise ValueError(f'Invalid epoch headers in {path}: {error}') from error
        sequences[(configuration, key)].append(dict(file=path, start=start, end=end))
    rows = []
    for (configuration, key), members in sorted(sequences.items()):
        partitions = []
        end = None
        for member in sorted(members, key=lambda m: m['start']):
            if end is None or member['start'] - end > 2.:
                partitions.append([])
            partitions[-1].append(member)
            end = max(end, member['end']) if end is not None else member['end']
        for partition in partitions:
            start = min(m['start'] for m in partition)
            end = max(m['end'] for m in partition)
            epoch = assignments.get(key, Time(start, format='mjd').isot[:10])
            date.fromisoformat(epoch)
            rows.append(dict(grating=configuration[0], filter=configuration[1],
                             sequence=key, epoch=epoch, start=Time(start, format='mjd').isot,
                             end=Time(end, format='mjd').isot,
                             files=sorted(m['file'] for m in partition)))
    groups = defaultdict(list)
    for row in rows:
        groups[(row['grating'], row['filter'])].append(row)
    for configuration, group in groups.items():
        ordered = sorted(group, key=lambda r: r['start'])
        episodes = []
        end = None
        for row in ordered:
            start = datetime.fromisoformat(row['start'])
            if end is None or (start - end).total_seconds() > 2 * 86400:
                episodes.append([])
            episodes[-1].append(row)
            end = max(end, datetime.fromisoformat(row['end'])) if end else datetime.fromisoformat(row['end'])
        labels = set()
        for episode in episodes:
            explicit = {assignments[r['sequence']] for r in episode if r['sequence'] in assignments}
            if len(explicit) > 1:
                raise ValueError('Epoch assignments split a contemporaneous episode')
            label = next(iter(explicit)) if explicit else episode[0]['start'][:10]
            if label in labels:
                raise ValueError('Epoch assignments cannot join episodes separated by more than two days')
            labels.add(label)
            for row in episode:
                row['epoch'] = label
        method = 'cube' if len({r['epoch'] for r in group}) == 1 else 'detector'
        for row in group:
            row['method'] = method
    return rows


def file_epochs(rows):
    return {filename: row['epoch'] for row in rows for filename in row['files']}


def write_epoch_table(rows, destination):
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open('w', newline='') as handle:
        columns = ['target', 'grating', 'filter', 'sequence', 'start', 'end',
                   'epoch', 'observing_epoch', 'background_group', 'method', 'background', 'files']
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction='ignore')
        writer.writeheader()
        for row in rows:
            writer.writerow(dict(row, files=';'.join(row['files'])))


def prepare_epoch_fs(target, reduced, rows, pointing_grouping='auto', pointing_separation=1.):
    """Build canonical pointing S2Ds and shared backgrounds, retaining epoch input links.

    Original FS CALs are linked, never modified. No combined background curve
    is copied into a dated directory. New curves require scientific review.
    """
    from nirspec_ninja.pipeline import leggos
    reduced = Path(reduced)
    wanted = {(r['grating'], r['filter'], r['sequence']): r['epoch']
              for r in rows if r['method'] == 'detector'}
    fs_files = sorted((reduced / 'FS' / 'L2b').glob('*_cal.fits'))
    selected = defaultdict(list)
    found = set()
    for filename in fs_files:
        h = fits.getheader(filename)
        sequence = '/'.join(str(h[k]).zfill(n) for k, n in
                            (('PROGRAM', 5), ('OBSERVTN', 3), ('VISIT', 3)))
        key = (str(h['GRATING']).upper(), str(h['FILTER']).upper(), sequence)
        if key in wanted:
            selected[wanted[key]].append(filename)
            found.add(key)
    if set(wanted) - found:
        raise FileNotFoundError(f'Missing epoch FS CALs in {reduced}: {sorted(set(wanted) - found)}')
    for epoch, members in sorted(selected.items()):
        root = reduced / 'FS' / epoch
        l2b = root / 'L2b'
        l2b.mkdir(parents=True, exist_ok=True)
        expected = {p.name for p in members}
        stale = {p.name for p in l2b.glob('*_cal.fits')} - expected
        if stale:
            raise ValueError(f'Stale epoch FS membership in {l2b}: {sorted(stale)}')
        products = list(members)
        for filename in members:
            s2d = filename.with_name(filename.name.replace('_cal.fits', '_s2d.fits'))
            if s2d.is_file():
                products.append(s2d)
        for filename in products:
            link = l2b / filename.name
            if not link.exists():
                link.symlink_to(filename.resolve())
            elif link.resolve() != filename.resolve():
                raise ValueError(f'Unexpected epoch FS CAL: {link}')
    # Canonical pointing products and shared backgrounds are built once across
    # all observing episodes, rather than publishing competing epoch fits.
    leggos.run_fixed_slit_pipeline(target, reduced, [], runspec2=False,
                                  runspec3=True, runextract=True, rungradients=True,
                                  runsources=False, fs_root=reduced / 'FS',
                                  pointing_grouping=pointing_grouping,
                                  pointing_separation=pointing_separation)
    print(f'Review shared background groups under {reduced / "FS" / "backgrounds"}', flush=True)
