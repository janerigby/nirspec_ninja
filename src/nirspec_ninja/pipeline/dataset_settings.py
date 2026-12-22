"""Dataset-specific sky registration and cube footprints for IFU reductions.

New targets use pipeline astrometry and automatic footprints. Existing LEGGOS
corrections remain target defaults for future reductions; they are not measured
again here. Offsets are (RA, Dec) in arcsec, in cube_build offset_file convention.
Their original measurement provenance and uncertainties are not recorded.
"""

import re

# Historical pointings include SUNBURST1SKY, without a separator before SKY.
# These two OFFSET names are reviewed dedicated sky pointings. Match only
# their suffix so family-name extraction retains the science target name.
# Other OFFSET pointings must not be assumed to be sky.
BACKGROUND_SUFFIX = re.compile(
    r'(?:^|[-_.])(?:BACKGROUND|BKG|SKY)$|(?<=\d)SKY$'
    r'|(?<=^SPT0418-47-IFU)-OFFSET$|(?<=^SPT2147-50-IFU)-OFFSET$', re.I)


LEGGOS_TARGETS = (
    'SGAS1110', 'SGAS2111', 'SGAS1050', 'SGAS1527', 'SGAS1429', 'COSMIC.EYE',
    'SGAS1723', 'SGAS1226', 'SPT0418-47', 'SPT2147-50', 'SGAS1402m28',
)
PROGRAMS = {'WAZ': '02566', 'SUNBURST': '02555'}


def reduction_role(directory):
    """Select science inputs, or dedicated sky inputs for a sky-only directory.

    Never mix the two roles in an association or fixed-slit reduction.
    Check RATEs as well as CALs so incomplete science reductions cannot fall
    back to unrelated background calibrations.
    """
    from pathlib import Path
    root = Path(directory)
    for role in ('sci', 'bkg'):
        if (any((root / 'L2a' / role).glob('*_rate.fits')) or
                any((root / 'L2b' / role).glob('*_cal.fits'))):
            return role
    return 'sci'

# Preserve the numerical expressions used by the original driver.
ASTROMETRIC_OFFSETS = {
    'COSMIC.EYE': {'PRISM': (0.04427999992913101, 0.13320000000023313),
                   'G235M': (-0.016199999959098932, -0.16164000000005174)},
    'SGAS1429': {'PRISM': (0.0748, 0.1256), 'G235M': (0.0748, 0.1256)},
    'SGAS1110': {'PRISM': (0.4 - 0.2, 0.01368),
                 'G235M': (0.4 - 0.2, 0.01368), 'G140H': (0.11 - 0.05, -0.14)},
    'SGAS1527': {'PRISM': (0.154, 0.065), 'G235M': (0.104, 0.103)},
    'SGAS1050': {'PRISM': (0.09, 0.1184), 'G235M': (0.084, 0.1116)},
    'SGAS2111': {'PRISM': (-0.039, -0.134), 'G235M': (-0.039, -0.134)},
}
# The original code used G235M for G235H, described as close enough by eye.
for _offsets in ASTROMETRIC_OFFSETS.values():
    _offsets['G235H'] = _offsets['G235M']

# Recorded but NOT applied in the existing SUNBURST branch. Enabling these
# requires establishing which observations/reference image they describe.
SUNBURST_INACTIVE_OFFSETS = {'G140H': (-1.25, 0.48), 'G235M': (-1.25, 0.48)}
SPECIAL_SUBSETS = {'SGAS1110': {'WOPRONLY': 'jw03843005*cal.fits'}}
SUNBURST_INACTIVE_GEOMETRY = {
    'P1': (67, 61, 237.5198779, -78.1830012),
    'P2P3': (65, 75, 237.5008791, -78.1864364),
}
SUNBURST_OBSERVATION_GROUPS = {
    'P1': ('02101', '10101'),
    'P2P3': ('04101', '12101', '06101', '14101'),
}

# (x pixels, y pixels, RA degrees, Dec degrees), unchanged from LEGGOS.
CUBE_GEOMETRY = {
    'COSMIC.EYE': (59, 65, 323.8028721, -1.0287456),
    'SGAS1110': (59, 79, 167.5832686, 64.9974530),
    'SGAS1429': (55, 51, 217.4787892, 12.0439266),
    'SGAS1527': (53, 53, 231.9388828, 6.8719792),
    'SGAS1050': (109, 79, 162.6633975, 0.2910689),
    'SGAS2111': (79, 75, 317.8276240, -1.2412612),
}


def canonical_target(name):
    """Keep historical position suffixes; accept arbitrary new target names."""
    if name.upper() == 'COSMICEYE':
        return 'COSMIC.EYE'
    known = (*LEGGOS_TARGETS, 'SPARKLER', 'SUNBURST', 'J1757132', 'WAZ')
    matches = [target for target in known if name.upper() == target.upper()
               or any(name.upper().startswith(target.upper() + separator)
                      for separator in ('-', '.', '_'))]
    return max(matches, key=len) if matches else name


def cube_geometry(target):
    geometry = CUBE_GEOMETRY.get(canonical_target(target))
    return dict(zip(('nspax_x', 'nspax_y', 'ra_center', 'dec_center'), geometry)) if geometry else {}


def sunburst_groups(calfiles):
    """Keep legacy position membership, rejecting files it would silently omit."""
    from pathlib import Path
    groups = {name: [file for file in calfiles
                     if any(f'_{segment}_' in Path(file).name for segment in segments)]
              for name, segments in SUNBURST_OBSERVATION_GROUPS.items()}
    assigned = {file for members in groups.values() for file in members}
    if assigned != set(calfiles) or not assigned:
        raise ValueError('SUNBURST exposures do not match the legacy P1/P2P3 groups; '
                         'review observation membership before building cubes')
    return {name: members for name, members in groups.items() if members}
