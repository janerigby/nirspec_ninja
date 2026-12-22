#!/bin/tcsh -f
# Compatibility wrapper: compare saved backgrounds without extraction or pooling.
# Usage: tcsh regenerate_background_comparisons.tcsh [Reduced_v3.0p] [--dry-run | other options]
set script_dir = "$0:h"
set repo_dir = "$script_dir/.."
set ninja_python = "$HOME/AI_experiments/References_and_Tools/JWSTDP-3.0.0-10-py314-macos-arm64/bin/python"
set reduction_root = "$HOME/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p"
if ($#argv > 0) then
    if ("$argv[1]" !~ --*) then
        set reduction_root = "$argv[1]"
        shift argv
    endif
endif
if ($?PYTHONPATH) then
    setenv PYTHONPATH "${repo_dir}/src:${PYTHONPATH}"
else
    setenv PYTHONPATH "${repo_dir}/src"
endif
"$ninja_python" -u -m nirspec_ninja.pipeline.regenerate_background_comparisons --output-root "$reduction_root" $argv:q
exit $status
