#!/usr/bin/env bash
#
# openfhe-configurator: stage a HEXL-enabled build, patch NoiseFlooding to 40 bits,
# then build.
#
# Run from inside a cloned openfhe-configurator directory, or pass its path:
#   ./setup-openfhe-hexl-nf40.sh [/path/to/openfhe-configurator]
#
# Env overrides (consumed by the upstream build script):
#   OPENFHE_INSTALL_DIR   install prefix   (default: <root>/openfhe-staging/install)
#   CMAKE_FLAGS           extra cmake args (e.g. "-DCMAKE_BUILD_TYPE=Debug")

set -euo pipefail

ROOT="${1:-$PWD}"
cd "$ROOT"
ROOT="$PWD"

HDR="openfhe-configurator/openfhe-staging/openfhe-development/src/pke/include/constants-defs.h"

say() { printf '\n\033[1;34m==> %s\033[0m\n' "$*"; }
die() { printf '\n\033[1;31mERROR: %s\033[0m\n' "$*" >&2; exit 1; }

# ---------------------------------------------------------------- sanity ----
[[ -x scripts/configure.sh ]] \
  || die "openfhe-configurator/scripts/configure.sh not found. Run this from the openfhe-configurator clone (or pass its path)."

for t in git cmake make g++; do
  command -v "$t" >/dev/null || die "missing required tool: $t"
done

# --------------------------------------------------------------- 1. stage ---
# configure.sh prompts:
#   (a) "A previous staging directory exists, delete?"  -- only if openfhe-staging exists
#   (b) "stage an openfhe-development build?"           -> n
#   (c) "stage an openfhe-hexl build?"                  -> y
# We remove openfhe-staging ourselves so prompt (a) never fires and the answer
# sequence is deterministic. Feeding a stray extra "y" would otherwise land on
# prompt (b) and stage a plain (non-HEXL) build.
say "Removing any previous staging directory"
rm -rf openfhe-configurator/openfhe-staging

say "Staging HEXL-enabled build (scripts/configure.sh <<< 'n', 'y')"
# NOTE: configure.sh calls `exit 1` on its SUCCESS path, so its exit status is
# meaningless. `|| true` keeps `set -e` from killing us; success is verified below.
printf 'n\ny\n' | scripts/configure.sh || true

[[ -f "$HDR" ]] || die "staging failed - $HDR not present. Re-run scripts/configure.sh manually to see the error."
say "Staging OK"

# --------------------------------------------------------------- 2. patch ---
# Target state (openfhe-development v1.5.1, src/pke/include/constants-defs.h):
#   NUM_MODULI_MULTIPARTY = 1     (was 2)
#   MULTIPARTY_MOD_SIZE   = 40    (was 60 for NATIVEINT==128, MAX_MODULUS_SIZE otherwise)
# => one additional 40-bit modulus for NOISE_FLOODING_MULTIPARTY.
say "Patching NoiseFlooding in $HDR"
cp -n "$HDR" "$HDR.orig" 2>/dev/null || true

python3 - "$HDR" <<'PY'
import re, sys
path = sys.argv[1]
src  = open(path).read()
rules = [
    (r'(\bNUM_MODULI_MULTIPARTY\s*=\s*)[A-Za-z0-9_]+', r'\g<1>1',  'NUM_MODULI_MULTIPARTY', 1),
    (r'(\bMULTIPARTY_MOD_SIZE\s*=\s*)[A-Za-z0-9_]+',   r'\g<1>40', 'MULTIPARTY_MOD_SIZE',   2),
]
for pat, rep, name, want in rules:
    src, n = re.subn(pat, rep, src)
    if n != want:
        sys.exit(f"patch failed: {name} matched {n} time(s), expected {want}. "
                 "Upstream layout changed - inspect the header by hand.")
open(path, 'w').write(src)
PY

say "Resulting NoiseFlooding enum"
sed -n '/^enum NoiseFlooding/,/^};/p' "$HDR"

say "Diff against pristine header"
diff -u "$HDR.orig" "$HDR" || true

# --------------------------------------------------------------- 3. build ---
say "Building (CMAKE_FLAGS=${CMAKE_FLAGS:-<none>} OPENFHE_INSTALL_DIR=${OPENFHE_INSTALL_DIR:-<default>})"
openfhe-configurator/scripts/build-openfhe-development.sh

say "Done. Library installed to ${OPENFHE_INSTALL_DIR:-$ROOT/openfhe-staging/install}"