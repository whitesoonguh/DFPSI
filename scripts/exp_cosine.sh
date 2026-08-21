#!/usr/bin/env bash

set -uo pipefail

usage() {
  cat >&2 <<EOF
Usage: $0

  Cosine similarity experiments. All axes run by default.

  Section 7.1, THREADS_71:
    axis n        Fig: mode 0, d=D_FIX, log2N from LOG2N, pairs from QPAIRS

  Section 7.2, THREADS_72:
    axis cmp_fpmt Table comp_cos upper: mode 0, (M,N)=(1, CMP_N), d=D_FIX
    axis cmp_fpsi Table comp_cos lower: mode 1, M=N=CMP_MN, d=D_FIX

  Section 7.3:
    axis mt       Table multithread (cosine columns): mode 0, N=MT_N, d=D_FIX
                  (uses THREADS_72; the table reports both 1T and 48T)
    axis bio      App 2 (biometric authentication): mode 0, N=BIO_N, d=D_FIX,
                  pairs from BIO_QPAIRS, THREADS_73

  QPAIRS is a space-separated list of q1:q2. NOTE: the paper writes these as
  (n1, n2); whether the binary's q1 equals n1 or n1-1 depends on the
  quantization scale convention, so set QPAIRS to whatever the binary expects.

  The CSV keeps one row per run with online_ms and comm_MB only; everything
  else stays in the raw logs under \$OUTDIR/raw and can be re-parsed later.

  Units follow the binary: time in ms, comm in MB (10^6 bytes).

  Examples:
    DRYRUN=1 $0
    REPS=5 $0
    AXES="cmp_fpmt cmp_fpsi" THREADS_72="1 48" $0
    AXES="n" QPAIRS="11:8" LOG2N="16 18 20" $0
EOF
}
[[ "${1:-}" == "-h" || "${1:-}" == "--help" ]] && { usage; exit 0; }

ABORT=0
trap 'ABORT=1; echo; echo "interrupted, stopping after current run" >&2' INT TERM

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ROOT=${ROOT:-$(cd -- "$SCRIPT_DIR/.." && pwd)}

BIN=${BIN:-$ROOT/build/main_cos}
OUTDIR=${OUTDIR:-$ROOT/results/COSINE_$(date +%Y%m%d-%H%M%S)}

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
    n)                  echo "$THREADS_71" ;;
    cmp_fpmt|cmp_fpsi)  echo "$THREADS_72" ;;
    mt)                 echo "$THREADS_72" ;;   # table reports 1T and 48T
    bio)                echo "$THREADS_73" ;;
    *)                  echo "$THREADS_71" ;;
  esac
}

AXES=${AXES:-"n cmp_fpmt cmp_fpsi mt bio"}

# 0: FPMT ours | 1: FPSI ours
# The axis n sweep is single-query (FPMT); the other axes carry their own mode.
SWEEP_MODE=${SWEEP_MODE:-0}

# quantization precisions, q1:q2
QPAIRS=${QPAIRS:-"11:5 15:5 11:8 15:8"}

D_FIX=${D_FIX:-512}
THRES=${THRES:-0.3}
LOG2N=${LOG2N:-"14 15 16 17 18 19 20"}

# Sec 7.2 Table comp_cos: d=512, MN=2^16
CMP_N=${CMP_N:-65536}            # FPMT: (M,N) = (1, CMP_N)
CMP_MN=${CMP_MN:-256}            # FPSI: M = N = CMP_MN

# Sec 7.3 Table multithread (cosine columns)
MT_N=${MT_N:-1048576}

# Sec 7.3 Application 2 (biometric authentication)
BIO_N=${BIO_N:-1000000}
BIO_QPAIRS=${BIO_QPAIRS:-"11:5 15:5 11:8 15:8"}

mode_name() {
  case "$1" in
    0) echo fpmt_ours ;; 1) echo fpsi_ours ;; *) echo unknown ;;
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

BEGIN { pre = axis "," mode "," mname "," numItem "," log2n "," numQuery "," dim \
              "," q1 "," q2 "," thres "," threads "," rep "," status "," rc "," wall
        online_ms = ""; comm_mb = "" }

/^[ \t]*online total/         { online_ms = lastnum($0); next }
/^[ \t]*online payload total/ { comm_mb   = lastnum($0); next }

END { print pre "," online_ms "," comm_mb }
AWK

[[ -f "$CSV" ]] || echo "axis,mode,mode_name,numItem,log2N,numQuery,dim,q1,q2,thres,threads,rep,status,rc,wall_s,online_ms,comm_MB" > "$CSV"
: > "$FAIL"

NPAIR=$(set -- $QPAIRS; echo $#)
NBIOPAIR=$(set -- $BIO_QPAIRS; echo $#)
NLOG2N=$(set -- $LOG2N; echo $#)

TOTAL=0; DONE=0
for ax in $AXES; do
  nthr=$(set -- $(threads_for "$ax"); echo $#)
  case "$ax" in
    n)        TOTAL=$((TOTAL + NLOG2N * NPAIR * REPS * nthr)) ;;
    cmp_fpmt) TOTAL=$((TOTAL + NPAIR * REPS * nthr)) ;;
    cmp_fpsi) TOTAL=$((TOTAL + NPAIR * REPS * nthr)) ;;
    mt)       TOTAL=$((TOTAL + NPAIR * REPS * nthr)) ;;
    bio)      TOTAL=$((TOTAL + NBIOPAIR * REPS * nthr)) ;;
  esac
done
echo "planned runs: $TOTAL   axes: $AXES   ->  $OUTDIR"
[[ "$DRYRUN" != "0" ]] && exit 0

run_one() {   # axis numItem log2n dim q1 q2 rep nthr mode numQuery
  [[ "$ABORT" == "1" ]] && return
  local axis=$1 numItem=$2 log2n=$3 dim=$4 q1=$5 q2=$6 rep=$7 nthr=$8 mode=$9 numQuery=${10}
  local mname; mname=$(mode_name "$mode")
  DONE=$((DONE + 1))
  local tag="a${axis}_m${mode}_n${numItem}_d${dim}_q${q1}-${q2}_t${THRES}_Q${numQuery}_p${nthr}_r${rep}"
  local log="$RAW/$tag.log"

  if [[ "$FORCE" == "0" && -f "$log" ]] && grep -q '^__STATUS ok' "$log"; then
    echo "[$DONE/$TOTAL] skip $tag"; return
  fi

  echo "[$DONE/$TOTAL] run  $tag"
  local s e rc wall status
  s=$(date +%s.%N)
  OMP_NUM_THREADS="$nthr" timeout "$TIMEOUT" "$BIN" \
      "$numItem" "$dim" "$q1" "$q2" "$THRES" "$mode" "$numQuery" > "$log" 2>&1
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
      -v log2n="$log2n" -v numQuery="$numQuery" -v dim="$dim" \
      -v q1="$q1" -v q2="$q2" -v thres="$THRES" \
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
          for pair in $QPAIRS; do
            [[ "$ABORT" == "1" ]] && break
            q1=${pair%%:*}; q2=${pair##*:}
            for k in $LOG2N; do
              [[ "$ABORT" == "1" ]] && break
              run_one n $((1 << k)) "$k" "$D_FIX" "$q1" "$q2" "$rep" "$nthr" "$SWEEP_MODE" 1
            done
          done ;;
        cmp_fpmt)
          for pair in $QPAIRS; do
            [[ "$ABORT" == "1" ]] && break
            q1=${pair%%:*}; q2=${pair##*:}
            lg=$(log2of "$CMP_N")
            run_one cmp_fpmt "$CMP_N" "$lg" "$D_FIX" "$q1" "$q2" "$rep" "$nthr" 0 1
          done ;;
        cmp_fpsi)
          for pair in $QPAIRS; do
            [[ "$ABORT" == "1" ]] && break
            q1=${pair%%:*}; q2=${pair##*:}
            lg=$(log2of "$CMP_MN")
            run_one cmp_fpsi "$CMP_MN" "$lg" "$D_FIX" "$q1" "$q2" "$rep" "$nthr" 1 "$CMP_MN"
          done ;;
        mt)
          for pair in $QPAIRS; do
            [[ "$ABORT" == "1" ]] && break
            q1=${pair%%:*}; q2=${pair##*:}
            lg=$(log2of "$MT_N")
            run_one mt "$MT_N" "$lg" "$D_FIX" "$q1" "$q2" "$rep" "$nthr" 0 1
          done ;;
        bio)
          for pair in $BIO_QPAIRS; do
            [[ "$ABORT" == "1" ]] && break
            q1=${pair%%:*}; q2=${pair##*:}
            lg=$(log2of "$BIO_N")
            run_one bio "$BIO_N" "$lg" "$D_FIX" "$q1" "$q2" "$rep" "$nthr" 0 1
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