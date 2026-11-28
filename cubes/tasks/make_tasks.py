#!/usr/bin/env python3
"""Generate the task partition for region V1 (see report/KNOWN_STATE.md).

Each task = one contiguous (d,z) rectangle: d in [dlo, dhi], R = |z|/d in [rlo, rhi].
Coverage bookkeeping: task ids are stable, ranges are disjoint, and every completed
task lands in results/done.txt with its manifest.
"""
import json, sys

# Region V1 for k=627 (highest-density open case, uncontested):
#   d in [1.4815e18, 1.4815e18 + span], R in [3.4, 64]
K = 627
D0 = 1481500000000000000
SPAN = 1_000_000_000_000        # 1e12 d-values (~14 h of a 100-user network; extend as consumed)
TASK = 200_000_000              # 2e8 d per task (~25 min/core)
RLO, RHI = 3.4, 64.0

def main():
    out = []
    for i, lo in enumerate(range(D0, D0 + SPAN, TASK)):
        hi = lo + TASK - 1
        out.append({"id": f"T627-{i:05d}", "k": K, "dlo": lo, "dhi": hi,
                    "rlo": RLO, "rhi": RHI})
    with open("tasks/open.txt", "w") as f:
        for t in out:
            f.write(json.dumps(t) + "\n")
    print(f"{len(out)} tasks written to tasks/open.txt "
          f"(k={K}, d=[{D0}, {D0+SPAN}), R=[{RLO}, {RHI}])")

if __name__ == "__main__":
    main()
