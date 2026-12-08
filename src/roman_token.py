"""Where every roman-mast-tools command finds your MAST token.

One place, one order, for MAST searches (roman-mast, roman-fits, roman-phot,
...) and Engineering DB telemetry (roman-telem) alike:

    1. a token passed in code or on the command line (--api-token)
    2. the MAST_API_TOKEN environment variable
    3. the file ~/.mast_token (or the file named by $MAST_TOKEN_FILE)
    4. mast_api_token.txt in the current folder (older setups)

The easy way to set it up once, on any machine:

    roman-mast --save-token      # paste the token; saved to ~/.mast_token (mode 600)
    roman-mast --check-token     # logs in to MAST and says whether it worked

Get a token at https://auth.mast.stsci.edu/token. Never commit it.

This module only uses the standard library, so importing it is cheap.
"""

from __future__ import annotations

import os
from typing import Optional

TOKEN_URL = 'https://auth.mast.stsci.edu/token'
LEGACY_TOKEN_FILE = 'mast_api_token.txt'

TOKEN_HELP = (
    "No MAST token found. Create one at " + TOKEN_URL + ", then either run\n"
    "    roman-mast --save-token\n"
    "(saves it to ~/.mast_token) or set the MAST_API_TOKEN environment variable."
)


def token_file() -> str:
    """The token file this machine uses: $MAST_TOKEN_FILE, else ~/.mast_token."""
    return os.path.expanduser(os.environ.get('MAST_TOKEN_FILE') or '~/.mast_token')


def _read(path: str) -> Optional[str]:
    try:
        with open(path) as f:
            return f.read().strip() or None
    except (FileNotFoundError, IsADirectoryError, PermissionError):
        return None


def get_token(token: Optional[str] = None) -> Optional[str]:
    """Return the MAST token (see the module docstring for the order), or None."""
    if token and token.strip():
        return token.strip()
    env = os.environ.get('MAST_API_TOKEN', '').strip()
    if env:
        return env
    return _read(token_file()) or _read(LEGACY_TOKEN_FILE)


def token_source(token: Optional[str] = None) -> Optional[str]:
    """Say where get_token() found the token (for messages), or None."""
    if token and token.strip():
        return 'the command line'
    if os.environ.get('MAST_API_TOKEN', '').strip():
        return '$MAST_API_TOKEN'
    if _read(token_file()):
        return token_file()
    if _read(LEGACY_TOKEN_FILE):
        return os.path.abspath(LEGACY_TOKEN_FILE)
    return None


def require_token(token: Optional[str] = None) -> str:
    """get_token(), or raise RuntimeError with the set-up instructions."""
    tok = get_token(token)
    if not tok:
        raise RuntimeError(TOKEN_HELP)
    return tok


def save_token(token: str, path: Optional[str] = None) -> str:
    """Write *token* to *path* (default ~/.mast_token), readable only by you."""
    token = (token or '').strip()
    if not token:
        raise ValueError('empty token')
    path = os.path.expanduser(path or token_file())
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, 'w') as f:
        f.write(token + '\n')
    os.chmod(path, 0o600)       # also tighten a file that already existed
    return path
