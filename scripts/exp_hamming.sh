#!/usr/bin/env bash

set -uo pipefail

usage() {
  cat >&2 <<EOF
Usage: $0

  Hamming distance experiments. All axes run by default.

  Section 7.1 sweeps (FPMT), THREADS_71:
    axis n   : d=D_FIX, tau=T_FIX, log2N from LOG2N
    axis d   : N=N_FIX, tau=d*TAU_NUM/TAU_DEN, d from DLIST
    axis tau : N=N_FIX, d=D_FIX, tau from TLIST

  Section 7.2 comparison points, THREADS_72:
    axis cmp_fpmt : mode 0, d=CMP_FPMT_D, tau=CMP_FPMT_T, N from CMP_FPMT_N
    axis cmp_fpsi : mode 2, d=CMP_FPSI_D, tau=CMP_FPSI_T, M=N from CMP_FPSI_MN

  Section 7.3:
    axis mt   : Table multithread, mode 0, N=MT_N, d=D_FIX, tau from MT_TLIST
                (uses THREADS_72; the table reports both 1T and 48T)
    axis app1 : App 1 (PDQ perceptual hashing), mode 0, N=APP1_N,
                d=APP1_D, tau from APP1_TLIST, THREADS_73

  The CSV keeps one row per run with online_ms and comm_MB only; everything
  else stays in the raw logs under \$OUTDIR/raw and can be re-parsed later.

  Units follow the binary: time in ms, comm in MB (10^6 bytes).

  Examples:
    DRYRUN=1 $0
    REPS=5 $0
    AXES="cmp_fpmt cmp_fpsi" THREADS_72="1 48" $0
    AXES="tau" TLIST="4 8 16" $0
EOF
}
[[ "${1:-}" == "-h" || "${1:-}" == "--help" ]] && { usage; exit 0; }

ABORT=0
trap 'ABORT=1; echo; echo "interrupted, stopping after current run" >&2' INT TERM

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ROOT=${ROOT:-$(cd -- "$SCRIPT_DIR/.." && pwd)}

BIN=${BIN:-$ROOT/build/main_ham}
OUTDIR=${OUTDIR:-$ROOT/results/HAMMING_$(date +%Y%m%d-%H%M%S)}

REPS=${REPS:-1}
TIMEOUT=${TIMEOUT:-14400}
FORCE=${FORCE:-0}
DRYRUN=${DRYRUN:-0}

# per-section thread lists (space-separated; one run per value)
THREADS_71=${THREADS_71:-"1"}
THREADS_72=${THREADS_72:-"1 48"}
THREADS_73=${THREADS_73:-"48"}

threads_for() {
  case "$1" in
    n|d|tau)            echo "$THREADS_71" ;;
    cmp_fpmt|cmp_fpsi)  echo "$THREADS_72" ;;
    mt)                 echo "$THREADS_72" ;;   # table reports 1T and 48T
    app1)               echo "$THREADS_73" ;;
    *)                  echo "$THREADS_71" ;;
  esac
}

AXES=${AXES:-"n d tau cmp_fpmt cmp_fpsi mt app1"}

# 0: FPMT ours | 1: FPMT naive | 2: FPSI ours | 3: FPSI naive
# Section 7.1 sweeps are single-query (FPMT); the other axes carry their own mode.
SWEEP_MODE=${SWEEP_MODE:-0}

LOG2N=${LOG2N:-"14 15 16 17 18 19 20"}
DLIST=${DLIST:-"64 128 256 512 1024"}
TLIST=${TLIST:-"8 16 32 64 128 256"}

N_FIX=${N_FIX:-65536}
D_FIX=${D_FIX:-512}
T_FIX=${T_FIX:-128}
TAU_NUM=${TAU_NUM:-1}            # axis d uses tau = d * TAU_NUM / TAU_DEN
TAU_DEN=${TAU_DEN:-4}

# Section 7.2, Hamming distance -- FPMT (Table comp_FPMT)
CMP_FPMT_N=${CMP_FPMT_N:-"10000 100000 1000000"}
CMP_FPMT_D=${CMP_FPMT_D:-512}    # 400-dim vectors zero-padded to a power of two
CMP_FPMT_T=${CMP_FPMT_T:-7}

# Section 7.2, Hamming distance -- FPSI (Table comp_FPSI); M = N
CMP_FPSI_MN=${CMP_FPSI_MN:-"256 1024 4096"}
CMP_FPSI_D=${CMP_FPSI_D:-128}
CMP_FPSI_T=${CMP_FPSI_T:-4}

# Section 7.3, Table multithread (Hamming columns)
MT_N=${MT_N:-1048576}
MT_TLIST=${MT_TLIST:-"8 32 128"}

# Section 7.3, Application 1 (copyright infringement detection, PDQ hashes)
APP1_N=${APP1_N:-1000000}
APP1_D=${APP1_D:-256}
APP1_TLIST=${APP1_TLIST:-"79 86"}

mode_name() {
  case "$1" in
    0) echo fpmt_ours ;; 1) echo fpmt_naive ;;
    2) echo fpsi_ours ;; 3) echo fpsi_naive ;; *) echo unknown ;;
  esac
}

log2of() { awk -v n="$1" 'BEGIN{ printf "%g", log(n)/log(2) }'; }

[[ -x "$BIN" ]] || { echo "binary not found or not executable: $BIN" >&2; exit 1; }

RAW="$OUTDIR/raw"; CSV="$OUTDIR/metrics.csv"
FAIL="$OUTDIR/failures.txt"; AWKF="$OUTDIR/parse.awk"
mkdir -p "$RAW"

cat > "$AWKF" <<'AWK'
function isnum(s) { return s ~ /^-?[0-9]+(\.[0-9]+)?$/ }
function lastnum(line,   n, a, i) {
  n = split(line, a, /[ \t]+/)
  for (i = n; i >= 1; i--) if (isnum(a[i])) return a[i]
  return ""
}

BEGIN { pre = axis "," mode "," mname "," numItem "," log2n "," numQuery "," dim "," thres \
              "," threads "," rep "," status "," rc "," wall
        online_ms = ""; comm_mb = "" }

/^[ \t]*online total/         { online_ms = lastnum($0); next }
/^[ \t]*online payload total/ { comm_mb   = lastnum($0); next }

END { print pre "," online_ms "," comm_mb }
AWK

[[ -f "$CSV" ]] || echo "axis,mode,mode_name,numItem,log2N,numQuery,dim,thres,threads,rep,status,rc,wall_s,online_ms,comm_MB" > "$CSV"
: > "$FAIL"

TOTAL=0; DONE=0
count_axis() {
  local ax=$1
  local nthr; nthr=$(set -- $(threads_for "$ax"); echo $#)
  case "$ax" in
    n)        set -- $LOG2N       ;;
    d)        set -- $DLIST       ;;
    tau)      set -- $TLIST       ;;
    cmp_fpmt) set -- $CMP_FPMT_N  ;;
    cmp_fpsi) set -- $CMP_FPSI_MN ;;
    mt)       set -- $MT_TLIST    ;;
    app1)     set -- $APP1_TLIST  ;;
    *) return ;;
  esac
  TOTAL=$((TOTAL + $# * REPS * nthr))
}
for ax in $AXES; do count_axis "$ax"; done
echo "planned runs: $TOTAL   axes: $AXES   ->  $OUTDIR"
[[ "$DRYRUN" != "0" ]] && exit 0

run_one() {   # axis numItem log2n dim thres rep nthr mode numQuery
  [[ "$ABORT" == "1" ]] && return
  local axis=$1 numItem=$2 log2n=$3 dim=$4 thres=$5 rep=$6 nthr=$7 mode=$8 numQuery=$9
  local mname; mname=$(mode_name "$mode")
  DONE=$((DONE + 1))
  local tag="a${axis}_m${mode}_n${numItem}_d${dim}_t${thres}_q${numQuery}_p${nthr}_r${rep}"
  local log="$RAW/$tag.log"

  if [[ "$FORCE" == "0" && -f "$log" ]] && grep -q '^__STATUS ok' "$log"; then
    echo "[$DONE/$TOTAL] skip $tag"; return
  fi

  echo "[$DONE/$TOTAL] run  $tag"
  local s e rc wall status
  s=$(date +%s.%N)
  OMP_NUM_THREADS="$nthr" timeout "$TIMEOUT" "$BIN" \
      "$numItem" "$dim" "$thres" "$mode" "$numQuery" > "$log" 2>&1
  rc=$?
  # 130 = SIGINT, 143 = SIGTERM forwarded from the foreground process group
  [[ $rc -eq 130 || $rc -eq 143 ]] && ABORT=1
  e=$(date +%s.%N)
  wall=$(awk -v a="$s" -v b="$e" 'BEGIN{printf "%.3f", b-a}')

  if   [[ $rc -eq 0   ]]; then status=ok
  elif [[ $rc -eq 124 ]]; then status=timeout
  elif [[ $rc -eq 130 || $rc -eq 143 ]]; then status=interrupted
  else                        status=fail; fi
  echo "__STATUS $status rc=$rc wall_s=$wall" >> "$log"
  [[ "$status" != "ok" ]] && echo "$tag  status=$status rc=$rc" >> "$FAIL"

  # the awk END block always emits one row, with empty metrics on failure
  awk -v axis="$axis" -v mode="$mode" -v mname="$mname" -v numItem="$numItem" \
      -v log2n="$log2n" -v numQuery="$numQuery" -v dim="$dim" -v thres="$thres" \
      -v threads="$nthr" -v rep="$rep" -v status="$status" -v rc="$rc" -v wall="$wall" \
      -f "$AWKF" "$log" >> "$CSV"
}

for ax in $AXES; do
  [[ "$ABORT" == "1" ]] && break
  for rep in $(seq 1 "$REPS"); do
    [[ "$ABORT" == "1" ]] && break
    for nthr in $(threads_for "$ax"); do
      [[ "$ABORT" == "1" ]] && break
      case "$ax" in
        n)
          for k in $LOG2N; do
            [[ "$ABORT" == "1" ]] && break
            run_one n $((1 << k)) "$k" "$D_FIX" "$T_FIX" "$rep" "$nthr" "$SWEEP_MODE" 1
          done ;;
        d)
          for d in $DLIST; do
            [[ "$ABORT" == "1" ]] && break
            tau=$(( d * TAU_NUM / TAU_DEN ))
            lg=$(log2of "$N_FIX")
            run_one d "$N_FIX" "$lg" "$d" "$tau" "$rep" "$nthr" "$SWEEP_MODE" 1
          done ;;
        tau)
          for t in $TLIST; do
            [[ "$ABORT" == "1" ]] && break
            lg=$(log2of "$N_FIX")
            run_one tau "$N_FIX" "$lg" "$D_FIX" "$t" "$rep" "$nthr" "$SWEEP_MODE" 1
          done ;;
        cmp_fpmt)
          for n in $CMP_FPMT_N; do
            [[ "$ABORT" == "1" ]] && break
            lg=$(log2of "$n")
            run_one cmp_fpmt "$n" "$lg" "$CMP_FPMT_D" "$CMP_FPMT_T" "$rep" "$nthr" 0 1
          done ;;
        cmp_fpsi)
          for mn in $CMP_FPSI_MN; do
            [[ "$ABORT" == "1" ]] && break
            lg=$(log2of "$mn")
            run_one cmp_fpsi "$mn" "$lg" "$CMP_FPSI_D" "$CMP_FPSI_T" "$rep" "$nthr" 2 "$mn"
          done ;;
        mt)
          for t in $MT_TLIST; do
            [[ "$ABORT" == "1" ]] && break
            lg=$(log2of "$MT_N")
            run_one mt "$MT_N" "$lg" "$D_FIX" "$t" "$rep" "$nthr" 0 1
          done ;;
        app1)
          for t in $APP1_TLIST; do
            [[ "$ABORT" == "1" ]] && break
            lg=$(log2of "$APP1_N")
            run_one app1 "$APP1_N" "$lg" "$APP1_D" "$t" "$rep" "$nthr" 0 1
          done ;;
        *) echo "unknown axis: $ax" >&2 ;;
      esac
    done
  done
done

echo
[[ "$ABORT" == "1" ]] && echo "ABORTED after $DONE run(s)"
echo "csv      : $CSV   ($(($(wc -l < "$CSV") - 1)) rows)"
echo "raw logs : $RAW"
echo "failures : $(wc -l < "$FAIL") -> $FAIL"