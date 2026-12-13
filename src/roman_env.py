"""Safe defaults for the environment variables roman-mast-tools relies on.

Nothing here needs a site setup script: every `roman-*` CLI calls
`apply_defaults()` at start (via `roman_cmdlog.logged`), and so does
`roman_photometry` on import. A variable the user already set is never
changed.

| variable | default | why it matters |
| --- | --- | --- |
| CRDS_SERVER_URL | https://roman-crds.stsci.edu | the `crds` package otherwise asks the HST server, and Roman zeropoints / reference files are not found |
| CRDS_PATH | ~/crds_cache | where reference files are cached |
| ROMAN_PHOT_OUTPUT_ROOT | (unset: the current folder, as each tool says) | where outputs go |
| STPSF_PATH | (unset: stpsf's own search) | STPSF data files; roman-phot checks them at start |
"""
import os

CRDS_SERVER_DEFAULT = 'https://roman-crds.stsci.edu'
CRDS_PATH_DEFAULT = os.path.join('~', 'crds_cache')


def apply_defaults():
    """Set CRDS_SERVER_URL and CRDS_PATH when they are not set; returns the
    names that were filled in."""
    filled = []
    if not os.environ.get('CRDS_SERVER_URL'):
        os.environ['CRDS_SERVER_URL'] = CRDS_SERVER_DEFAULT
        filled.append('CRDS_SERVER_URL')
    if not os.environ.get('CRDS_PATH'):
        os.environ['CRDS_PATH'] = os.path.expanduser(CRDS_PATH_DEFAULT)
        filled.append('CRDS_PATH')
    return filled
