# Online JWST discovery tests

We check whether mission discovery retains sampled raw exposures and target directories, and whether public AWS locations have usable sizes. No science files are downloaded.

| Case | Status | Result |
| --- | --- | --- |
| science | pass | 4782 exposures retrieved; 3749 selected files. |
| 4125:nirspec | pass | Route: mission; 288 mission files; 6 sampled reference files; 0 missing; 0 directory mismatches; 1 AWS HEAD checks. Reference: /Users/jrrigby1/AI_experiments/Coding/nirspec_ninja/run_metrics/online_discovery_20261218T140053/01_4125_nirspec |
| 3843:nirspec | pass | Route: mission; 96 mission files; 96 sampled reference files; 0 missing; 0 directory mismatches; 2 AWS HEAD checks. Reference: /Users/jrrigby1/AI_experiments/Coding/nirspec_ninja/run_metrics/online_discovery_20261218T140053/02_3843_nirspec |

Each case directory contains its own summary and log; successful queries also save ECSV tables and filename differences.

Limits: CAOM comparisons use a reproducible observation sample, not a full-program completeness audit. Timings may include library/server caches. Size checks use HEAD requests on a small sample; transfer integrity and proprietary authentication are not tested. Cases that use CAOM fallback do not validate the production mission fast path. Missing sizes or untested cases prevent an overall pass.
