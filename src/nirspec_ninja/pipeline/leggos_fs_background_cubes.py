"""Compatibility alias for background_subtract_IFUcubes.

Use ``python -m nirspec_ninja.pipeline.background_subtract_IFUcubes`` to subtract
validated contemporaneous sky from existing IFU reductions.
"""
from .background_subtract_IFUcubes import main, discover_reduced_targets, pipeline


if __name__ == '__main__':
    main()
