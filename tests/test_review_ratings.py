"""Unavailable spectra leave the review queue without erasing human judgments."""
from nirspec_ninja.fixed_slit.experimental.review_ratings import normalize_decisions, rating_for


def test_unavailable_unreviewed_defaults_to_skipped_and_preserves_notes():
    records=[dict(input='missing.csv',status='skipped'),dict(input='explicit.csv',status='skipped'),
             dict(input='bad.csv',status='skipped'),dict(input='ready.csv',status='ok')]
    original={'explicit':dict(status='unreviewed',notes='inspect background',masks=[]),
              'bad':dict(status='bad',notes='unusable',masks=[])}
    normalized=normalize_decisions(records,original)
    assert normalized['missing']['status']=='skipped'
    assert normalized['explicit']==dict(status='skipped',notes='inspect background',masks=[])
    assert normalized['bad']==original['bad']
    assert rating_for(records[3],normalized)=='unreviewed'
    assert original['explicit']['status']=='unreviewed'
    assert normalize_decisions(records,normalized)==normalized
