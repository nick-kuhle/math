#!/usr/bin/env python3
"""Validate kwss_search engine against Eric Chen's OEIS A271782 datasets.
1) For k=2..1024, search (0, 2^20] and compare candidate sets with chen_lists.txt EXACTLY.
2) Report mismatch details if any. Exit 0 iff perfect match.
"""
import subprocess, sys, re, os

ENG = "/home/user/project_kwss/src/kwss_search"
DATA = "/home/user/project_kwss/data"
BOUND = 1 << 20

def parse_chen_lists(path):
    lists = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or ':' not in line: continue
            k, rest = line.split(':', 1)
            k = int(k.strip())
            vals = [int(x) for x in rest.replace('\n',' ').split(',') if x.strip()]
            lists[k] = sorted(set(vals))
    return lists

def run_engine(k, hi):
    out = subprocess.run([ENG, str(k), "0", str(hi), "10"], capture_output=True, text=True).stdout
    cands, warns = [], 0
    found2 = False
    for line in out.splitlines():
        m = re.match(r"CANDIDATE k=(\d+) p=(\d+)", line)
        if m:
            p = int(m.group(2))
            if p == 2:
                found2 = True
            else:
                cands.append(p)  # chen_lists covers ODD k-WSS only
        if line.startswith("WARN"): warns += 1
    return sorted(set(cands)), warns, found2

def main():
    chen = parse_chen_lists(os.path.join(DATA, "chen_lists.txt"))
    ok = fail = 0
    fails = []
    total_warn = 0
    p2_rule_violations = []
    for k in range(2, 1025):
        cands, warns, found2 = run_engine(k, BOUND)
        total_warn += warns
        expect = chen.get(k, [])
        if cands == expect:
            ok += 1
        else:
            fail += 1
            fails.append((k, expect, cands))
        # structural rule: p=2 is k-WSS iff 4|k  (equivalently a(4n)=2 in A271782)
        if found2 != (k % 4 == 0):
            p2_rule_violations.append(k)
    print(f"EXACT MATCH (odd primes) k=2..1024 vs chen_lists (<=2^20): ok={ok} fail={fail} warn={total_warn}")
    for (k, e, c) in fails[:20]:
        print(f"  MISMATCH k={k}: chen={e} engine={c}")
    print(f"p=2 rule (2 is k-WSS iff 4|k) violations: {len(p2_rule_violations)} {p2_rule_violations[:10]}")
    if fail == 0 and total_warn == 0 and not p2_rule_violations:
        print("VALIDATION PERFECT")
        return 0
    return 1

if __name__ == "__main__":
    sys.exit(main())
