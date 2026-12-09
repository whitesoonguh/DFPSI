#!/usr/bin/env bash
#
# HEXL-enabled OpenFHE with the randbfv t | Q patch.
#
# Run this from OUTSIDE openfhe-configurator. The script clones openfhe-configurator into
# target-dir (default ./openfhe-configurator), stages, patches and builds OpenFHE inside that
# clone (openfhe-staging/), and changes nothing else in your working directory.
#
#   ./build_openfhe.sh [target-dir]
#
#     target-dir   where openfhe-configurator is / will be cloned.
#                  default: ./openfhe-configurator
#
# Env:
#   OPENFHE_INSTALL_DIR   install prefix (default: <target>/openfhe-staging/install)
#   CMAKE_FLAGS           extra cmake args
#   JOBS                  parallel compile jobs (default: min(nproc, MemAvailable / 2 GB))

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TARGET="${1:-./openfhe-configurator}"
REPO="https://github.com/openfheorg/openfhe-configurator.git"
# Pinned configurator commit; its scripts/vars.sh selects openfhe-development v1.5.0 and openfhe-hexl v1.5.0.0
CONFIGURATOR_COMMIT="4fec1c4ac21aa4fd15d0ea015267b05ba028dbbd"
BACKUP_DIR="$(mktemp -d)"          # backups live OUTSIDE the clone
trap 'rm -rf "$BACKUP_DIR"' EXIT

say() { printf '\n\033[1;34m==> %s\033[0m\n' "$*"; }
die() { printf '\n\033[1;31mERROR: %s\033[0m\n' "$*" >&2; exit 1; }

for t in git cmake make g++ python3; do
  command -v "$t" >/dev/null || die "missing required tool: $t"
done

# about 1 GB per compile job was measured for this build; 2 GB per job leaves a margin
if [[ -z "${JOBS:-}" ]]; then
  mem_kb=$(awk '/MemAvailable/ {print $2}' /proc/meminfo)
  JOBS=$(( mem_kb / (2 * 1024 * 1024) ))
  (( JOBS > $(nproc) )) && JOBS=$(nproc)
  (( JOBS < 1 )) && JOBS=1
fi
[[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || die "JOBS must be a positive integer, got '$JOBS'"

# ------------------------------------------------------------------ clone ---
if [[ -d "$TARGET/.git" ]]; then
  say "Using existing clone at $TARGET"
elif [[ -e "$TARGET" ]]; then
  die "$TARGET exists but is not a git clone."
else
  say "Cloning openfhe-configurator into $TARGET"
  git clone "$REPO" "$TARGET"
  git -C "$TARGET" checkout --quiet "$CONFIGURATOR_COMMIT"
fi
[[ "$(git -C "$TARGET" rev-parse HEAD)" == "$CONFIGURATOR_COMMIT" ]] \
  || die "$TARGET is not at the pinned openfhe-configurator commit $CONFIGURATOR_COMMIT"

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
# randbfv: BFVRNS with t | Q (q_0 = t * p); see randbfv/openfhe_patch/patch_t_divides_q.py
say "Patching BFVRNS for t | Q (randbfv)"
python3 "$SCRIPT_DIR/randbfv/openfhe_patch/patch_t_divides_q.py" "$TARGET/openfhe-staging/openfhe-development"

# ------------------------------------------------------------------ build ---
# The upstream scripts/build-openfhe-development.sh runs an unbounded `make -j`, which can
# exhaust memory. A `make` shim in the temporary directory (outside the clone) turns a bare
# -j into -j$JOBS; sub-makes share its job server.
mkdir -p "$BACKUP_DIR/bin"
cat > "$BACKUP_DIR/bin/make" <<EOF
#!/usr/bin/env bash
args=()
for a in "\$@"; do
  if [[ "\$a" == "-j" ]]; then args+=("-j$JOBS"); else args+=("\$a"); fi
done
exec "$(command -v make)" "\${args[@]}"
EOF
chmod +x "$BACKUP_DIR/bin/make"

say "Building (make -j$JOBS)"
( cd "$TARGET" && PATH="$BACKUP_DIR/bin:$PATH" scripts/build-openfhe-development.sh )

say "Done -> ${OPENFHE_INSTALL_DIR:-$TARGET/openfhe-staging/install}"