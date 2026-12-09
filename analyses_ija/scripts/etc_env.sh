# Environment for the pre-registered PandExo / Pandeia 2026.7 comparison.
# Source this from the compare script; do not export into the UHI venv.
# ROOT is the analyses_ija/ directory (parent of scripts/), not a machine path.
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export pandeia_refdata="${pandeia_refdata:-$ROOT/etc_data/pandeia_data-2026.7-jwst}"
# The 2026.7 PSF tarball unpacks into a directory still named rc1; VERSION_PSF reads 2026.7.
export PSF_DIR="${PSF_DIR:-$ROOT/etc_data/pandeia_psfs-2026.7rc1-jwst}"
# Filled after the Synphot/Phoenix/Vega layout is known:
if [ -n "${PYSYN_CDBS:-}" ]; then
  :
elif [ -d "$ROOT/etc_data/synphot/grp/redcat/trds" ]; then
  export PYSYN_CDBS="$ROOT/etc_data/synphot/grp/redcat/trds"
elif [ -d "$ROOT/etc_data/synphot/cdbs" ]; then
  export PYSYN_CDBS="$ROOT/etc_data/synphot/cdbs"
else
  export PYSYN_CDBS="$ROOT/etc_data/synphot"
fi
