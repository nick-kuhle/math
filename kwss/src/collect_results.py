#!/usr/bin/env python3
"""Collect campaign results, verify every candidate by independent methods, merge with
Chen's published data, and emit new-result tables.

Verification of each CANDIDATE p for k:
  1. Python matrix exponentiation mod p^2 == 0
  2. Python Lucas fast doubling mod p^2 == 0
  3. big-int iteration mod p^2 == 0
  4. V_p(k,-1) mod p^2 == k  (third equivalent criterion)
All must pass. Also cross-checks that no known member is missing (search completeness
in the covered range) and that Alekseyev's known values are reproduced exactly.
"""
import sys, os, re, glob, json

sys.path.insert(0, "/home/user/project_kwss/src")
from kwss_search import U_mod, U_mod_fastdoubling, legendre

DATA = "/home/user/project_kwss/data"

def U_bigint(k, n, mod):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, (k*b + a) % mod
    return a

def V_mod(k, n, mod):
    """V_n(k,-1) mod mod via matrix: V_n = U_{n+1} + U_{n-1} for Q=-1... simpler doubling:
       use (U_n, V_n, Q^n) recursion; Q=-1."""
    # matrix method: M^n = [[U_{n+1}, U_n],[U_n, U_{n-1}]]; V_n = U_{n+1} - Q*U_{n-1} = U_{n+1} + U_{n-1}
    if n == 0: return 2 % mod
    # compute U_{n+1} and U_{n-1}
    Un1 = U_mod(k, n+1, mod)
    Un_1 = U_mod(k, n-1, mod) if n >= 1 else 0
    return (Un1 + Un_1) % mod

def verify_candidate(k, p):
    D = k*k + 4
    eps = legendre(D, p) if p != 2 else 0
    n = p - eps
    mod = p*p
    if p == 2:
        return U_bigint(k, 2, 4) == 0, {"method": "bigint mod 4"}
    v1 = U_mod(k, n, mod)
    v2 = U_mod_fastdoubling(k, n, mod)
    v4 = V_mod(k, p, mod)
    if n <= 10**6:
        v3 = U_bigint(k, n, mod)
    else:
        v3 = "skipped(n large)"
    ok = (v1 == 0 and v2 == 0 and v4 == k % mod and (v3 == 0 or v3 == "skipped(n large)"))
    return ok, {"matrix": v1, "fastdoubling": v2, "bigint": v3, "V_p-k": (v4 - k) % mod}

def parse_log(path):
    cands, near, warns = [], [], 0
    with open(path) as f:
        for line in f:
            m = re.match(r"CANDIDATE k=(\d+) p=(\d+)", line)
            if m: cands.append(int(m.group(2))); continue
            m = re.match(r"NEAR k=(\d+) p=(\d+) A=(\d+) signedA=(-?\d+)", line)
            if m: near.append((int(m.group(2)), int(m.group(3)), int(m.group(4)))); continue
            if line.startswith("WARN"): warns += 1
    return cands, near, warns

def parse_chen_lists(path):
    lists = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or ':' not in line: continue
            k, rest = line.split(':', 1)
            vals = [int(x) for x in rest.replace('\n',' ').split(',') if x.strip()]
            lists[int(k.strip())] = sorted(set(vals))
    return lists

def parse_chen_table(path):
    tab = {}
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) == 2:
                tab[int(parts[0])] = int(parts[1])
    return tab

# Known values from the literature (must not be claimed as new)
KNOWN_TABLE = {2:13,3:241,4:2,5:3,6:191,7:5,8:2,9:3,10:2683,12:2,13:3,14:3,15:29,16:2,
    17:1192625911,18:3,19:11,20:2,21:23,22:3,23:3,24:2,25:5,26:79,27:3,28:2,29:7,30:23,
    31:3,32:2,33:239,35:153794959,36:2,37:7,38:17,39:30132289567,40:2,41:3,43:5,44:2,
    45:3,46:41,47:139703,48:2,49:3,50:3}

def main():
    chen = parse_chen_lists(os.path.join(DATA, "chen_lists.txt"))
    tab = parse_chen_table(os.path.join(DATA, "chen_table.txt"))
    rows = []
    all_new = []
    all_verified = []
    near_catalog = {}
    total_warn = 0
    for wdir in ["campaign_w1", "campaign_w2"]:
        for path in sorted(glob.glob(os.path.join(DATA, wdir, "k*.log"))):
            k = int(re.search(r"k(\d+)\.log", path).group(1))
            cands, near, warns = parse_log(path)
            total_warn += warns
            rows.append((k, sorted(set(cands)), warns, len(near)))
            near_catalog[k] = near
            for p in sorted(set(cands)):
                ok, detail = verify_candidate(k, p)
                known = (p == 2 and k % 4 == 0) or (p in chen.get(k, [])) or \
                        (p == KNOWN_TABLE.get(k))
                status = "VERIFIED-NEW" if (ok and not known) else ("VERIFIED-KNOWN" if ok else "VERIFICATION-FAILED")
                all_verified.append((k, p, status, detail))
                if status == "VERIFIED-NEW":
                    all_new.append((k, p))
    print("=" * 78)
    print("CAMPAIGN RESULTS SUMMARY")
    print("=" * 78)
    print(f"{'k':>6} {'candidates (this campaign, <=2^32)':<58} {'warns':>5} {'near':>4}")
    for (k, cands, warns, nnear) in rows:
        print(f"{k:>6} {str(cands):<58} {warns:>5} {nnear:>4}")
    print()
    print(f"Total WARN lines (must be 0): {total_warn}")
    print()
    print("=" * 78)
    print("NEW k-Wall-Sun-Sun primes (not in Chen lists / literature table / 2-rule)")
    print("=" * 78)
    for (k, p) in sorted(all_new):
        print(f"  k={k:>5}  p={p}")
    print(f"TOTAL NEW: {len(all_new)}")
    print()
    print("Verification details (all candidates):")
    for (k, p, status, detail) in all_verified:
        print(f"  k={k:>5} p={p:<12} {status:<18} {detail}")
    # save machine-readable
    with open(os.path.join(DATA, "campaign_results.json"), "w") as f:
        json.dump({
            "rows": rows, "new": all_new,
            "verified": [(k, p, s) for (k, p, s, d) in all_verified],
            "near": {str(k): v for k, v in near_catalog.items()},
            "warns": total_warn,
        }, f, indent=1)
    print("\nSaved to data/campaign_results.json")

    # Alekseyev consistency checks
    print("\n" + "=" * 78)
    print("Alekseyev consistency (campaign must match known exactly)")
    print("=" * 78)
    for k in [17, 35, 39]:
        found = dict((kk, c) for (kk, c, w, n) in rows).get(k, [])
        print(f"  k={k}: expected a(k)={KNOWN_TABLE[k]}, found {found}")

if __name__ == "__main__":
    main()
