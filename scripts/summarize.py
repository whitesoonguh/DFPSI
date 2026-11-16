#!/usr/bin/env python3
"""Mean and sample std over repetitions of a metrics.csv written by run_revision.sh,
with the end-to-end latency over a network (Section 7.2: LAN; Appendix C: WAN):

    e2e = online_ms / 1000 + 8 * comm_MB / bandwidth_Mbps + (messages / 2) * RTT

messages = 4 for the decoupled protocols (query, [[a_x]], seeds, [[d_x]]) and 2 for the naive
protocol (query, result). Defaults: LAN 10 Gbps / 0.2 ms RTT, WAN 200 Mbps / 80 ms RTT.

    python3 scripts/summarize.py results/HAMMING_.../metrics.csv [--lan 10000 0.2] [--wan 200 80]

Writes summary.csv next to metrics.csv (only rows with status ok) and prints it.
"""
import argparse, csv, math, statistics, sys
from pathlib import Path

PER_RUN = {"rep", "status", "rc", "wall_s"}


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", type=Path)
    ap.add_argument("--lan", nargs=2, type=float, default=[10000.0, 0.2], metavar=("MBPS", "RTT_MS"))
    ap.add_argument("--wan", nargs=2, type=float, default=[200.0, 80.0], metavar=("MBPS", "RTT_MS"))
    a = ap.parse_args()

    with a.csv.open() as f:
        rows = list(csv.DictReader(f))
    if not rows:
        sys.exit("no rows")
    cols = list(rows[0].keys())
    # numeric metric columns: everything after wall_s except the strategy name
    metrics = cols[cols.index("wall_s") + 1:]
    keys = [c for c in cols if c not in PER_RUN and c not in metrics]

    def e2e(r, mbps, rtt_ms):
        on, comm = num(r["online_ms"]), num(r["comm_MB"])
        if on is None or comm is None:
            return None
        messages = 2 if "naive" in r["mode_name"] else 4
        return on / 1000.0 + 8.0 * comm / mbps + messages / 2 * rtt_ms / 1000.0

    groups = {}
    for r in rows:
        if r["status"] != "ok":
            continue
        r["lan_e2e_s"] = e2e(r, *a.lan)
        r["wan_e2e_s"] = e2e(r, *a.wan)
        groups.setdefault(tuple(r[k] for k in keys), []).append(r)

    out_metrics = metrics + ["lan_e2e_s", "wan_e2e_s"]
    header = keys + ["n_ok"] + [f"{m}_{s}" for m in out_metrics for s in ("mean", "std")]
    out = a.csv.with_name("summary.csv")
    with out.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for k, rs in groups.items():
            line = list(k) + [len(rs)]
            for m in out_metrics:
                v = [x for x in (num(r[m]) if m in r else None for r in rs) if x is not None]
                line += [f"{statistics.mean(v):.6g}" if v else "",
                         f"{statistics.stdev(v):.3g}" if len(v) > 1 else ""]
            w.writerow(line)
    print(out.read_text(), end="")
    print(f"-> {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
