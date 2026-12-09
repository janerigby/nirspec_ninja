"""Human-review categories, distinct from extraction processing outcomes."""
import copy
from pathlib import Path

LABELS = {'unreviewed':'Unreviewed', 'mask requested':'Mask requested',
          'good':'Good', 'skipped':'Skipped', 'bad':'Bad'}
PRIORITY = {status:index for index,status in enumerate(LABELS)}


def rating_for(record, decisions):
    rating = decisions.get(Path(record['input']).stem,{}).get('status','unreviewed')
    if record['status']=='skipped' and rating=='unreviewed':
        return 'skipped'
    return rating


def normalize_decisions(records, decisions):
    """Move unavailable, unrated spectra out of the human review queue."""
    result = copy.deepcopy(decisions)
    for record in records:
        key = Path(record['input']).stem
        if rating_for(record,result)=='skipped' and key not in result:
            result[key] = dict(status='skipped',notes='',masks=[])
        elif rating_for(record,result)=='skipped' and result[key]['status']=='unreviewed':
            result[key]['status'] = 'skipped'
    return result
