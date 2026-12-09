#!/usr/bin/env bash
#
# Reduced-scale experiments with the randomized-BFV ([HMS25]) version,
# REPS repetitions each: the experiments of scripts/exp_full.sh with the protocol runs (ham, cos)
# at set sizes up to N = 2^16 (except N = 100K in Tables 4, 15) and main_misc Bench #4 (Table 13) with 2^20 instead of 2^24 masking
# values; at most 4 threads (48 -> 4, Table 3 sweep 1/4).
#   - N sweeps (Fig. 5, Tables 9, 12): N = 2^14, 2^15, 2^16
#   - Hamming FPMT comparison (Tables 4, 15): N = 10K, 100K
#   - Hamming FPSI comparison (Tables 5, 16): (M, N) = (2^8, 2^8), (2^10, 2^10)
#   - cosine FPMT/FPSI comparison (Tables 6, 17): as in exp_full.sh
#   - runs at N = 2^20 (Table 3, Hamming sender privacy) and N = 10^6 (Table 6a): N = 2^16
#   - Table 2 ablation: the proposed protocol only, without the naive protocol (ABL_NAIVE=0)
#   - threads: 4 instead of 48 (Tables 4-6, 6a, 13, 14) and 1/4 instead of 1/4/8/16/32/48 (Table 3)
#
#   scripts/exp_reduced.sh              # everything, results under $OUT
#   DRYRUN=1 scripts/exp_reduced.sh     # planned runs per step only
#   STEPS="ham cos" REPS=3 scripts/exp_reduced.sh
#
# Steps (STEPS, default all, in this order):
#   misc     main_misc 1048576 (Bench #1-#4: Tables 8, 13, 14) and main_misc rand (randomized contexts:
#            parameters and key generation time), each with MISC_THREADS (default "1 4")
#   ham      Hamming axes n d tau (Fig. 5a, Tables 9-11), cmp_fpmt cmp_fpsi (Tables 4, 5, 15, 16),
#            app1 (Table 6a upper), sp (sender privacy), abl (Table 2, without the naive protocol), mt with SCALE_THREADS
#            (Table 3)
#   cos      cosine axes n (Fig. 5b, Table 12), cmp_fpmt cmp_fpsi (Tables 6, 17), bio (Table 6a
#            lower), sp (Table 18), mt with SCALE_THREADS (Table 3)
# Each step writes <step>/metrics.csv and, through scripts/summarize.py, <step>/summary.csv
# (mean/std over REPS, LAN and WAN end-to-end latency). Re-running with the same OUT skips the
# runs that already finished (FORCE=1 reruns them).
#
# Env: OUT, STEPS, REPS (1), MISC_THREADS ("1 4"),
#      SCALE_THREADS ("1 4"), ABL_NAIVE (0), TIMEOUT, DRYRUN, FORCE

set -uo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd -- "$SCRIPT_DIR/.." && pwd)

OUT=${OUT:-$ROOT/results/exp_reduced_$(date +%Y%m%d-%H%M%S)}
STEPS=${STEPS:-"misc ham cos"}
export REPS=${REPS:-1}
MISC_THREADS=${MISC_THREADS:-"1 4"}
SCALE_THREADS=${SCALE_THREADS:-"1 4"}
DRYRUN=${DRYRUN:-0}
TIMEOUT=${TIMEOUT:-14400}
ABORT=0

# ---- guarded runs and metric parsing
CHILD=
install_trap() {
  trap 'ABORT=1; echo; echo "interrupted, stopping after current run" >&2; [[ -n "$CHILD" ]] && kill -TERM "$CHILD" 2>/dev/null' INT TERM
}

# run_guarded <log> <command...>: runs the command under TIMEOUT with output to <log>;
# sets RUN_RC (124 timeout, 143 terminated)
run_guarded() {
  local log=$1; shift
  timeout "$TIMEOUT" "$@" > "$log" 2>&1 &
  CHILD=$!
  wait "$CHILD"; RUN_RC=$?
  CHILD=
}

# run_status: status of the last run_guarded (ok | timeout | interrupted | fail)
run_status() {
  if   [[ $RUN_RC -eq 0   ]]; then echo ok
  elif [[ $RUN_RC -eq 124 ]]; then echo timeout
  elif [[ $RUN_RC -eq 130 || $RUN_RC -eq 143 ]]; then echo interrupted
  else echo fail; fi
}

METRIC_COLS=$(awk -v header=1 -f "$SCRIPT_DIR/parse_metrics.awk" /dev/null)

# ---- Hamming distance (main_ham)
ham_body() {

  BIN=$ROOT/build/main_ham

  REPS=${REPS:-1}
  TIMEOUT=${TIMEOUT:-14400}
  FORCE=${FORCE:-0}
  DRYRUN=${DRYRUN:-0}


  # per-section thread lists (space-separated; one run per value)
  THREADS_71=${THREADS_71:-"1"}
  THREADS_72=${THREADS_72:-"1 4"}
  THREADS_73=${THREADS_73:-"4"}
  THREADS_SP=${THREADS_SP:-"1"}

  threads_for() {
    case "$1" in
      n|d|tau|abl)        echo "$THREADS_71" ;;
      sp)                 echo "$THREADS_SP" ;;
      cmp_fpmt|cmp_fpsi)  echo "$THREADS_72" ;;
      mt)                 echo "$SCALE_THREADS" ;;
      app1)               echo "$THREADS_73" ;;
      *)                  echo "$THREADS_71" ;;
    esac
  }

  AXES=${AXES:-"n d tau cmp_fpmt cmp_fpsi mt app1 sp abl"}

  # main_ham modes (randomized BFV): 0 FPMT ours | 1 FPSI ours | 2 FPMT naive | 3 FPMT ours with
  # sender privacy
  # Section 7.1 sweeps are single-query (FPMT); the other axes carry their own mode.
  SWEEP_MODE=${SWEEP_MODE:-0}

  LOG2N=${LOG2N:-"14 15 16"}
  DLIST=${DLIST:-"64 128 256 512 1024"}
  TLIST=${TLIST:-"8 16 32 64 128 256"}

  N_FIX=${N_FIX:-65536}
  D_FIX=${D_FIX:-512}
  T_FIX=${T_FIX:-128}
  TAU_NUM=${TAU_NUM:-1}            # axis d uses tau = d * TAU_NUM / TAU_DEN
  TAU_DEN=${TAU_DEN:-4}

  # Section 7.2, Hamming distance -- FPMT (Table comp_FPMT)
  CMP_FPMT_N=${CMP_FPMT_N:-"10000 100000"}
  CMP_FPMT_D=${CMP_FPMT_D:-512}    # 400-dim vectors zero-padded to a power of two
  CMP_FPMT_T=${CMP_FPMT_T:-7}

  # Section 7.2, Hamming distance -- FPSI (Table comp_FPSI); M = N
  CMP_FPSI_MN=${CMP_FPSI_MN:-"256 1024"}
  CMP_FPSI_D=${CMP_FPSI_D:-128}
  CMP_FPSI_T=${CMP_FPSI_T:-4}

  # Section 7.3, Table multithread (Hamming columns)
  MT_N=${MT_N:-65536}
  MT_TLIST=${MT_TLIST:-"8 32 128"}

  # Section 7.3, Application 1 (copyright infringement detection, PDQ hashes)
  APP1_N=${APP1_N:-65536}
  APP1_D=${APP1_D:-256}
  APP1_TLIST=${APP1_TLIST:-"79 86"}

  # Sender privacy (FPMT): the proposed protocol (mode 0) and its sender-privacy variant (mode 3)
  # at the Application 1 dimension and thresholds
  SP_N=${SP_N:-65536}
  SP_D=${SP_D:-$APP1_D}
  SP_TLIST=${SP_TLIST:-$APP1_TLIST}

  # Table 2, ablation on decoupling (Hamming FPMT, d = D_FIX)
  ABL_N=${ABL_N:-65536}
  ABL_TLIST=${ABL_TLIST:-"4 8 16 32 64 128"}
  ABL_NAIVE=${ABL_NAIVE:-0}           # 1: the naive protocol (mode 2) once per tau; not run here by default

  mode_name() {
    case "$1" in
      0) echo fpmt_ours_rand ;; 1) echo fpsi_ours_rand ;; 2) echo fpmt_naive_rand ;;
      3) echo fpmt_sp_rand ;; *) echo unknown ;;
    esac
  }

  log2of() { awk -v n="$1" 'BEGIN{ printf "%g", log(n)/log(2) }'; }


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
      sp)       set -- $SP_TLIST $SP_TLIST ;;   # modes 0 and 3 per tau
      abl)      set -- $(for t in $ABL_TLIST; do echo "$t"
                             [[ "$ABL_NAIVE" == "1" ]] && echo "${t}naive"; done) ;;
      *) return ;;
    esac
    TOTAL=$((TOTAL + $# * REPS * nthr))
  }
  for ax in $AXES; do count_axis "$ax"; done
  echo "planned runs: $TOTAL   axes: $AXES   ->  $OUTDIR"
  [[ "$DRYRUN" != "0" ]] && exit 0
  [[ -x "$BIN" ]] || { echo "binary not found or not executable: $BIN" >&2; exit 1; }

  RAW="$OUTDIR/raw"; CSV="$OUTDIR/metrics.csv"
  FAIL="$OUTDIR/failures.txt"; AWKF="$OUTDIR/parse_metrics.awk"
  mkdir -p "$RAW"

  cp "$SCRIPT_DIR/parse_metrics.awk" "$AWKF"

  [[ -f "$CSV" ]] || echo "axis,mode,mode_name,numItem,log2N,numQuery,dim,thres,threads,rep,status,rc,wall_s,$METRIC_COLS" > "$CSV"
  : > "$FAIL"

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
    local s e wall status
    s=$(date +%s.%N)
    run_guarded "$log" env OMP_NUM_THREADS="$nthr" "$BIN" \
        "$numItem" "$dim" "$thres" "$mode" "$numQuery"
    e=$(date +%s.%N)
    wall=$(awk -v a="$s" -v b="$e" 'BEGIN{printf "%.3f", b-a}')
    status=$(run_status)
    [[ "$status" == "interrupted" ]] && ABORT=1
    echo "__STATUS $status rc=$RUN_RC wall_s=$wall" >> "$log"
    [[ "$status" != "ok" ]] && echo "$tag  status=$status rc=$RUN_RC" >> "$FAIL"

    # the awk END block always emits one row, with empty metrics on failure
    awk -v pre="$axis,$mode,$mname,$numItem,$log2n,$numQuery,$dim,$thres,$nthr,$rep,$status,$RUN_RC,$wall" \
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
              run_one cmp_fpsi "$mn" "$lg" "$CMP_FPSI_D" "$CMP_FPSI_T" "$rep" "$nthr" 1 "$mn"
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
          sp)
            for t in $SP_TLIST; do
              [[ "$ABORT" == "1" ]] && break
              lg=$(log2of "$SP_N")
              run_one sp "$SP_N" "$lg" "$SP_D" "$t" "$rep" "$nthr" 0 1
              run_one sp "$SP_N" "$lg" "$SP_D" "$t" "$rep" "$nthr" 3 1
            done ;;
          abl)
            for t in $ABL_TLIST; do
              [[ "$ABORT" == "1" ]] && break
              lg=$(log2of "$ABL_N")
              run_one abl "$ABL_N" "$lg" "$D_FIX" "$t" "$rep" "$nthr" 0 1
              [[ "$ABL_NAIVE" == "1" ]] && run_one abl "$ABL_N" "$lg" "$D_FIX" "$t" "$rep" "$nthr" 2 1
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
  [[ "$ABORT" == "1" ]] && return 1
  return 0
}

# ---- cosine similarity (main_cos)
cos_body() {

  BIN=$ROOT/build/main_cos

  REPS=${REPS:-1}
  TIMEOUT=${TIMEOUT:-14400}
  FORCE=${FORCE:-0}
  DRYRUN=${DRYRUN:-0}


  # per-section thread lists (space-separated; one run per value)
  THREADS_71=${THREADS_71:-"1"}
  THREADS_72=${THREADS_72:-"1 4"}
  THREADS_73=${THREADS_73:-"4"}
  THREADS_SP=${THREADS_SP:-"1"}

  threads_for() {
    case "$1" in
      n)                  echo "$THREADS_71" ;;
      cmp_fpmt|cmp_fpsi)  echo "$THREADS_72" ;;
      mt)                 echo "$SCALE_THREADS" ;;
      bio)                echo "$THREADS_73" ;;
      sp)                 echo "$THREADS_SP" ;;
      *)                  echo "$THREADS_71" ;;
    esac
  }

  AXES=${AXES:-"n cmp_fpmt cmp_fpsi mt bio sp"}

  # main_cos modes (randomized BFV): 0 FPMT ours | 1 FPSI ours | 2 FPMT ours with sender privacy
  # The axis n sweep is single-query (FPMT); the other axes carry their own mode.
  SWEEP_MODE=${SWEEP_MODE:-0}

  # quantization precisions, q1:q2
  QPAIRS=${QPAIRS:-"11:5 15:5 11:8 15:8"}

  D_FIX=${D_FIX:-512}
  THRES=${THRES:-0.3}
  LOG2N=${LOG2N:-"14 15 16"}

  # Sec 7.2 Table comp_cos: d=512, MN=2^16
  CMP_N=${CMP_N:-65536}            # FPMT: (M,N) = (1, CMP_N)
  CMP_MN=${CMP_MN:-256}            # FPSI: M = N = CMP_MN

  # Sec 7.3 Table multithread (cosine columns): (n1, n2) = (11, 5), (15, 5), (15, 8) as in Table 3
  MT_QPAIRS=${MT_QPAIRS:-"11:5 15:5 15:8"}
  MT_N=${MT_N:-65536}

  # Sec 7.3 Application 2 (biometric authentication)
  BIO_N=${BIO_N:-65536}
  BIO_QPAIRS=${BIO_QPAIRS:-"11:5 15:5 11:8 15:8"}

  # Appendix C, Table 18 (sender privacy): FPMT, N = SP_N
  SP_N=${SP_N:-65536}

  mode_name() {
    case "$1" in
      0) echo fpmt_ours_rand ;; 1) echo fpsi_ours_rand ;; 2) echo fpmt_sp_rand ;; *) echo unknown ;;
    esac
  }

  log2of() { awk -v n="$1" 'BEGIN{ printf "%g", log(n)/log(2) }'; }


  NPAIR=$(set -- $QPAIRS; echo $#)
  NMTPAIR=$(set -- $MT_QPAIRS; echo $#)
  NBIOPAIR=$(set -- $BIO_QPAIRS; echo $#)
  NLOG2N=$(set -- $LOG2N; echo $#)

  TOTAL=0; DONE=0
  for ax in $AXES; do
    nthr=$(set -- $(threads_for "$ax"); echo $#)
    case "$ax" in
      n)        TOTAL=$((TOTAL + NLOG2N * NPAIR * REPS * nthr)) ;;
      cmp_fpmt) TOTAL=$((TOTAL + NPAIR * REPS * nthr)) ;;
      cmp_fpsi) TOTAL=$((TOTAL + NPAIR * REPS * nthr)) ;;
      mt)       TOTAL=$((TOTAL + NMTPAIR * REPS * nthr)) ;;
      bio)      TOTAL=$((TOTAL + NBIOPAIR * REPS * nthr)) ;;
      sp)       TOTAL=$((TOTAL + 2 * NPAIR * REPS * nthr)) ;;
    esac
  done
  echo "planned runs: $TOTAL   axes: $AXES   ->  $OUTDIR"
  [[ "$DRYRUN" != "0" ]] && exit 0
  [[ -x "$BIN" ]] || { echo "binary not found or not executable: $BIN" >&2; exit 1; }

  RAW="$OUTDIR/raw"; CSV="$OUTDIR/metrics.csv"
  FAIL="$OUTDIR/failures.txt"; AWKF="$OUTDIR/parse_metrics.awk"
  mkdir -p "$RAW"

  cp "$SCRIPT_DIR/parse_metrics.awk" "$AWKF"

  [[ -f "$CSV" ]] || echo "axis,mode,mode_name,numItem,log2N,numQuery,dim,q1,q2,thres,threads,rep,status,rc,wall_s,$METRIC_COLS" > "$CSV"
  : > "$FAIL"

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
    local s e wall status
    s=$(date +%s.%N)
    run_guarded "$log" env OMP_NUM_THREADS="$nthr" "$BIN" \
        "$numItem" "$dim" "$q1" "$q2" "$THRES" "$mode" "$numQuery"
    e=$(date +%s.%N)
    wall=$(awk -v a="$s" -v b="$e" 'BEGIN{printf "%.3f", b-a}')
    status=$(run_status)
    [[ "$status" == "interrupted" ]] && ABORT=1
    echo "__STATUS $status rc=$RUN_RC wall_s=$wall" >> "$log"
    [[ "$status" != "ok" ]] && echo "$tag  status=$status rc=$RUN_RC" >> "$FAIL"

    # the awk END block always emits one row, with empty metrics on failure
    awk -v pre="$axis,$mode,$mname,$numItem,$log2n,$numQuery,$dim,$q1,$q2,$THRES,$nthr,$rep,$status,$RUN_RC,$wall" \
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
            for pair in $MT_QPAIRS; do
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
          sp)
            for pair in $QPAIRS; do
              [[ "$ABORT" == "1" ]] && break
              q1=${pair%%:*}; q2=${pair##*:}
              lg=$(log2of "$SP_N")
              run_one sp "$SP_N" "$lg" "$D_FIX" "$q1" "$q2" "$rep" "$nthr" 0 1
              run_one sp "$SP_N" "$lg" "$D_FIX" "$q1" "$q2" "$rep" "$nthr" 2 1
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
  [[ "$ABORT" == "1" ]] && return 1
  return 0
}

install_trap

[[ "$DRYRUN" == "0" ]] && mkdir -p "$OUT"
echo "results -> $OUT   steps: $STEPS   reps: $REPS"

step() {   # step body [VAR=value ...]: runs the body in a subshell with OUTDIR=$OUT/<step>
  local name=$1 fn=$2; shift 2
  echo; echo "=== $name"
  ( export OUTDIR="$OUT/$name" "$@"; install_trap; ABORT=0; "$fn" )
  local rc=$?
  [[ $rc -ne 0 ]] && ABORT=1
  if [[ "$DRYRUN" == "0" && -s "$OUT/$name/metrics.csv" ]]; then
    python3 "$SCRIPT_DIR/summarize.py" "$OUT/$name/metrics.csv" > /dev/null
  fi
  return $rc
}

for step in $STEPS; do
  [[ "$ABORT" == "1" ]] && break
  case "$step" in
    misc)
      echo; echo "=== misc"
      [[ "$DRYRUN" != "0" ]] && { echo "main_misc and main_misc rand with OMP_NUM_THREADS in: $MISC_THREADS"; continue; }
      mkdir -p "$OUT/misc"
      for t in $MISC_THREADS; do
        [[ "$ABORT" == "1" ]] && break
        run_guarded "$OUT/misc/main_misc_${t}T.log" env OMP_NUM_THREADS=$t "$ROOT/build/main_misc" $((1 << 20))
        echo "main_misc ${t}T: $(run_status) rc=$RUN_RC"
        [[ "$ABORT" == "1" ]] && break
        run_guarded "$OUT/misc/main_misc_rand_${t}T.log" env OMP_NUM_THREADS=$t "$ROOT/build/main_misc" rand
        echo "main_misc rand ${t}T: $(run_status) rc=$RUN_RC"
      done ;;
    ham)     step ham ham_body AXES="n d tau cmp_fpmt cmp_fpsi app1 sp abl mt" ;;
    cos)     step cos cos_body AXES="n cmp_fpmt cmp_fpsi bio sp mt" ;;
    *) echo "unknown step: $step" >&2 ;;
  esac
done
