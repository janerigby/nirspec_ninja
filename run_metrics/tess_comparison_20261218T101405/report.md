# Tess mission-search comparison



We compare raw-exposure discovery speed and sampled completeness without downloading science files.



Run status: **failed**.



Tess mission discovery: 52.7 seconds; 3,749 unique files.

Original CAOM query and observation selection: 161.4 seconds. This excludes product retrieval.



Product batches completed: 0 of 12; failed: 0.

No product batches completed, so filename completeness has not been tested.



Program/observation groups: original 520, mission 522.

Original-only groups: []

Mission-only groups: [(1124, 4), (1124, 5)]

CAOM identifiers not assignable to one observation: 11; excluded from the group comparison.



Failure: TimeoutError('Timeout limit of 600 exceeded.')



**Conclusion:** Comparison incomplete; no completeness pass can be inferred.



Limits: the full original product discovery was not run. Observation-query timing alone is not a full-workflow speed comparison. Different metadata and exposure-time aggregation can change selection. Addition candidates and HEAD checks do not establish scientific equivalence. S3 size lookups are excluded.
