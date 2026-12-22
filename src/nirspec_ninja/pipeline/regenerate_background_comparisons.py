"""Compatibility entry point for saved-background comparisons.

Use background_diagnostics --compare-saved-backgrounds. This alias performs no
background extraction or pooling; use the default mode after changing FS choices.
"""
import sys

from .background_diagnostics import main as background_main


def main(argv=None):
    arguments = list(sys.argv[1:] if argv is None else argv)
    # Prepared backgrounds are always reused in the saved-comparison mode.
    arguments = [arg for arg in arguments if arg != '--reuse-variants']
    print('Comparing saved backgrounds; use background_diagnostics without a mode flag '
          'to refresh measurements and pools.', flush=True)
    return background_main(['--compare-saved-backgrounds', *arguments], legacy_summary=True)


if __name__ == '__main__':
    main()
