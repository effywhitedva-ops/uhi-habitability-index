"""Import the official UHI v6.1.1 modules without modifying the clone (why: the
pre-registration forbids editing that tree; a sys.path insert is enough)."""
import hashlib
import os
import sys

from config import CLONE, SNAP, SNAP_MD5


def assert_snapshot():
    """Refuse to proceed if the frozen catalogue is not the published snapshot."""
    digest = hashlib.md5(open(SNAP, "rb").read()).hexdigest()
    if digest != SNAP_MD5:
        raise SystemExit(f"Snapshot MD5 {digest} != {SNAP_MD5}")


def import_official():
    """Return (uhi_code, uhi_code_v6) loaded from the read-only clone."""
    src = os.path.join(CLONE, "src")
    if src not in sys.path:
        sys.path.insert(0, src)
    import uhi_code as u
    import uhi_code_v6 as v6
    return u, v6


def clone_commit():
    """Record the v6.1.1 commit actually present on disk (read-only git)."""
    import subprocess
    try:
        return subprocess.check_output(
            ["git", "-C", CLONE, "rev-parse", "HEAD"], text=True
        ).strip()
    except Exception as exc:
        return f"UNAVAILABLE: {exc}"
