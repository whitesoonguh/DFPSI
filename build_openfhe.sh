#!/usr/bin/env bash
#
# HEXL-enabled OpenFHE with NoiseFlooding set to 1 x 40-bit modulus.
#
# Run this from OUTSIDE openfhe-configurator. The script never writes into
# your working directory and leaves no files inside the clone.
#
#   ./build_openfhe.sh [target-dir]
#
#     target-dir   where openfhe-configurator is / will be cloned.
#                  default: ./openfhe-configurator
#
# Env:
#   OPENFHE_INSTALL_DIR   install prefix (default: <target>/openfhe-staging/install)
#   CMAKE_FLAGS           extra cmake args

set -euo pipefail

TARGET="${1:-./openfhe-configurator}"
REPO="https://github.com/openfheorg/openfhe-configurator.git"
BACKUP_DIR="$(mktemp -d)"          # backups live OUTSIDE the clone
trap 'rm -rf "$BACKUP_DIR"' EXIT

say() { printf '\n\033[1;34m==> %s\033[0m\n' "$*"; }
die() { printf '\n\033[1;31mERROR: %s\033[0m\n' "$*" >&2; exit 1; }

for t in git cmake make g++ python3; do
  command -v "$t" >/dev/null || die "missing required tool: $t"
done

# ------------------------------------------------------------------ clone ---
if [[ -d "$TARGET/.git" ]]; then
  say "Using existing clone at $TARGET"
elif [[ -e "$TARGET" ]]; then
  die "$TARGET exists but is not a git clone."
else
  say "Cloning openfhe-configurator into $TARGET"
  git clone "$REPO" "$TARGET"
fi

TARGET="$(cd "$TARGET" && pwd)"    # absolutise
HDR_REL="openfhe-staging/openfhe-development/src/pke/include/constants-defs.h"

# ------------------------------------------------------------------ stage ---
# The upstream scripts source `./scripts/vars.sh` with a relative path, so they
# MUST be invoked with cwd = clone root. We do that inside a subshell only; the
# caller's cwd is untouched.
#
# configure.sh prompt sequence:
#   (a) "previous staging directory exists, delete?"  <- only if it exists
#   (b) "stage an openfhe-development build?"  -> n
#   (c) "stage an openfhe-hexl build?"         -> y
# We delete openfhe-staging first so (a) never fires and the answers are fixed.
#
# NOTE: configure.sh calls `exit 1` on its SUCCESS path, so its status is
# meaningless; success is verified by checking for the staged header.
say "Staging HEXL build"
(
  cd "$TARGET"
  rm -rf openfhe-staging
  printf 'n\ny\n' | scripts/configure.sh || true
)
[[ -f "$TARGET/$HDR_REL" ]] || die "staging failed: $HDR_REL missing."

# ------------------------------------------------------------------ patch ---
# openfhe-development v1.5.1, src/pke/include/constants-defs.h:
#   NUM_MODULI_MULTIPARTY : 2                          -> 1
#   MULTIPARTY_MOD_SIZE   : 60 / MAX_MODULUS_SIZE      -> 40
say "Patching NoiseFlooding -> 1 x 40 bits"
HDR="$TARGET/$HDR_REL"
cp "$HDR" "$BACKUP_DIR/constants-defs.h.orig"

python3 - "$HDR" <<'PY'
import re, sys
path = sys.argv[1]
src  = open(path).read()
for pat, rep, name, want in [
    (r'(\bNUM_MODULI_MULTIPARTY\s*=\s*)[A-Za-z0-9_]+', r'\g<1>1',  'NUM_MODULI_MULTIPARTY', 1),
    (r'(\bMULTIPARTY_MOD_SIZE\s*=\s*)[A-Za-z0-9_]+',   r'\g<1>40', 'MULTIPARTY_MOD_SIZE',   2),
]:
    src, n = re.subn(pat, rep, src)
    if n != want:
        sys.exit(f"patch failed: {name} matched {n}x, expected {want}. Upstream layout changed.")
open(path, 'w').write(src)
PY

diff -u "$BACKUP_DIR/constants-defs.h.orig" "$HDR" || true

# ------------------------------------------------------------------ build ---
say "Building"
( cd "$TARGET" && scripts/build-openfhe-development.sh )

say "Done -> ${OPENFHE_INSTALL_DIR:-$TARGET/openfhe-staging/install}"