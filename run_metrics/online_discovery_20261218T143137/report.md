# Online JWST discovery tests

We check whether mission discovery retains sampled raw exposures and target directories, and whether public AWS locations have usable sizes. No science files are downloaded.

| Case | Status | Result |
| --- | --- | --- |
| science | pass | 4782 exposures retrieved; 3749 selected files. |
| 4125:nirspec | error | TimeoutError('Timeout limit of 600 exceeded.') |
| 3843:nirspec | error | TimeoutError('Timeout limit of 600 exceeded.') |

Each case directory contains its own summary and log; successful queries also save ECSV tables and filename differences.

Limits: CAOM comparisons use a reproducible observation sample, not a full-program completeness audit. Timings may include library/server caches. Size checks use HEAD requests on a small sample; transfer integrity and proprietary authentication are not tested. Cases that use CAOM fallback do not validate the production mission fast path. Missing sizes or untested cases prevent an overall pass.
