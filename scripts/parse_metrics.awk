# Metrics of one run log of main_ham / main_cos, appended to the CSV prefix `pre`.
# With -v header=1 (and no input) it prints the metric column names.
# Time in ms, sizes in MB (10^6 bytes) / kB (10^3 bytes), as the binaries print them.
function isnum(s) { return s ~ /^-?[0-9]+(\.[0-9]+)?$/ }
function lastnum(line,   n, a, i) {
  n = split(line, a, /[ \t]+/)
  for (i = n; i >= 1; i--) if (isnum(a[i])) return a[i]
  return ""
}
function kv(line, key,   re, m) {          # value of key=... on a [randbfv ...] line
  re = key "=[^ ]+"
  if (match(line, re)) { m = substr(line, RSTART + length(key) + 1, RLENGTH - length(key) - 1); return m }
  return ""
}
BEGIN {
  cols = "online_ms,comm_MB,offline_ms,rand_ms,ctx_ms,setup_MB,pk_MB,query_ms,dist_ms,opeprep_ms,opecomp_ms,threscomp_ms,final_ms,dc_ct_kB,tc_ct_kB,dc_n,dc_limbs,dc_log2Q,dc_keygen_ms,tc_n,tc_limbs,tc_log2Q,tc_keygen_ms"
  if (header) { print cols; exit }
  n = split(cols, C, ","); for (i = 1; i <= n; i++) V[C[i]] = ""
}
/^[ \t]*online total/                 { V["online_ms"] = lastnum($0); next }
/^[ \t]*online payload total/         { V["comm_MB"] = lastnum($0); next }
/^[ \t]*offline total/                { V["offline_ms"] = lastnum($0); next }
/^[ \t]*Sender randomness/            { V["rand_ms"] = lastnum($0); next }
/^[ \t]*Context generation/           { V["ctx_ms"] = lastnum($0); next }
/^[ \t]*context \+ eval keys/         { V["setup_MB"] = lastnum($0); next }
/^[ \t]*public keys \(Rand\)/         { V["pk_MB"] = lastnum($0); next }
/^[ \t]*Receiver query/               { V["query_ms"] = lastnum($0); next }
/^[ \t]*Sender dist comp/             { V["dist_ms"] = lastnum($0); next }
/^[ \t]*Receiver OPE prepare/         { V["opeprep_ms"] = lastnum($0); next }
/^[ \t]*Sender OPE comp/              { V["opecomp_ms"] = lastnum($0); next }
/^[ \t]*Sender threshold comp/        { V["threscomp_ms"] = lastnum($0); next }
/^[ \t]*Receiver finalize/            { V["final_ms"] = lastnum($0); next }
/^[ \t]*per ct:/ {
  if (match($0, /dcCtx [0-9.]+ kB/)) { split(substr($0, RSTART, RLENGTH), a, " "); V["dc_ct_kB"] = a[2] }
  if (match($0, /tcCtx [0-9.]+ kB/)) { split(substr($0, RSTART, RLENGTH), a, " "); V["tc_ct_kB"] = a[2] }
  if (!match($0, /Ctx/) && match($0, /[0-9.]+ kB/)) { split(substr($0, RSTART, RLENGTH), a, " "); V["dc_ct_kB"] = a[1] }
  next
}
/^\[randbfv (dcCtx|naiveCtx)\] t=[0-9]+ n=/ {
  V["dc_n"] = kv($0, "n"); V["dc_limbs"] = kv($0, "limbs"); V["dc_log2Q"] = kv($0, "log2Q"); V["dc_keygen_ms"] = kv($0, "keygen_ms"); next
}
/^\[randbfv tcCtx.*\] t=[0-9]+ n=/ {
  V["tc_n"] = kv($0, "n"); V["tc_limbs"] = kv($0, "limbs"); V["tc_log2Q"] = kv($0, "log2Q"); V["tc_keygen_ms"] = kv($0, "keygen_ms"); next
}
END {
  if (header) exit
  line = pre
  for (i = 1; i <= n; i++) line = line "," V[C[i]]
  print line
}
