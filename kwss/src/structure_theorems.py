#!/usr/bin/env python3
"""Structure of k-Wall-Sun-Sun sets: for fixed prime p, characterize {k : p is k-WSS}.

Theorem (to prove in report): for fixed odd prime p, the set
  S_p = { k mod p^2 : p^2 | U_{p-(D/p)}(k,-1) },  D=k^2+4,
is a union of residue classes mod p^2 (n in {p-1,p,p+1} depends on k mod p;
U_n(k,-1) mod p^2 depends on k mod p^2). For p=2: classes mod 4.

Verified here against Eric Chen's OEIS A271782 data (k=2..1024).
"""
import sys, os

DATA = "/home/user/project_kwss/data"

def U_mod(k, n, mod):
    if n == 0: return 0
    def mul(A, B):
        a1,b1,c1,d1 = A; a2,b2,c2,d2 = B
        return ((a1*a2+b1*c2)%mod,(a1*b2+b1*d2)%mod,(c1*a2+d1*c2)%mod,(c1*b2+d1*d2)%mod)
    res = (1%mod,0,0,1%mod)
    base = (k%mod,1%mod,1%mod,0)
    e = n
    while e:
        if e&1: res = mul(res, base)
        base = mul(base, base)
        e >>= 1
    return res[1]

def is_kwss_at_p(k, p):
    """p is a k-WSS prime? Uses the A271782/Alekseyev convention (incl. p|D and p=2)."""
    D = k*k + 4
    mod = p*p
    if p == 2:
        eps = 0
    else:
        d = D % p
        if d == 0: eps = 0
        else: eps = 1 if pow(d, (p-1)//2, p) == 1 else -1
    n = p - eps
    return U_mod(k, n, mod) == 0

def compute_S(p):
    """Residue classes k mod p^2 (or 4) for which p is k-WSS. Also verify class structure."""
    m = 4 if p == 2 else p*p
    classes = [k for k in range(m) if is_kwss_at_p(k, p)]
    # verify purely class-determined: test 2m..3m range agrees
    viol = []
    for k in range(m, 4*m):
        if is_kwss_at_p(k, p) != (k % m in classes):
            viol.append(k)
    return classes, viol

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

def main():
    chen = parse_chen_lists(os.path.join(DATA, "chen_lists.txt"))
    tab  = parse_chen_table(os.path.join(DATA, "chen_table.txt"))

    print("=" * 70)
    print("S_p = {k mod p^2 : p is a k-Wall-Sun-Sun prime}")
    print("=" * 70)
    Sp = {}
    for p in [2, 3, 5, 7, 11, 13]:
        classes, viol = compute_S(p)
        Sp[p] = classes
        m = 4 if p == 2 else p*p
        print(f"p={p}: modulus {m}, |S_p|={len(classes)} classes: {classes}")
        print(f"     class-structure violations in [m,4m): {len(viol)}")

    print()
    print("=" * 70)
    print("Cross-validation vs Chen's data (k=2..1024)")
    print("=" * 70)
    for p in [3, 5, 7]:
        m = p*p
        classes = set(Sp[p])
        bad = []
        for k in range(2, 1025):
            in_list = p in chen.get(k, [])
            pred = (k % m) in classes
            if in_list != pred:
                bad.append((k, in_list, pred))
        print(f"p={p}: predicted {{k : k mod {m} in {sorted(classes)}}} vs chen_lists: "
              f"{1023-len(bad)}/1023 agree, {len(bad)} violations")
        for b in bad[:8]:
            print(f"    k={b[0]}: chen_has_{p}={b[1]} predicted={b[2]}")

    # p=2 rule vs chen_table (a(k)=2 iff 2 is k-WSS iff smallest is 2)
    bad2 = [k for k in range(2, 1025) if (tab.get(k) == 2) != (k % 4 == 0)]
    print(f"p=2: a(k)=2 iff 4|k vs chen_table: {1023-len(bad2)}/1023 agree, {len(bad2)} violations")

    # 3-rule vs chen_table smallest: a(k)=3 iff 3 is k-WSS AND 4∤k  (2 smaller otherwise)
    # proven rule: 3 is k-WSS iff k mod 9 in {0,4,5}
    set9 = {0, 4, 5}
    bad3 = []
    for k in range(2, 1025):
        three_is = (k % 9) in set9
        two_is = (k % 4 == 0)
        pred_a3 = three_is and not two_is
        if (tab.get(k) == 3) != pred_a3:
            bad3.append(k)
    print(f"p=3: a(k)=3 iff (k mod 9 in {sorted(set9)} and 4∤k) vs chen_table: "
          f"{1023-len(bad3)}/1023 agree, {len(bad3)} violations")
    if bad3:
        print(f"    violating k: {bad3[:10]}")

    # Also verify Eric Chen's stated mod-36 set equals our derived set
    chen36 = {5, 9, 13, 14, 18, 22, 23, 27, 31}
    derived36 = {r for r in range(36) if (r % 9) in set9 and r % 4 != 0}
    print(f"Chen's stated set  mod 36: {sorted(chen36)}")
    print(f"derived (=9-rule ∩ 4∤k): {sorted(derived36)}  EQUAL={chen36 == derived36}")

    print()
    print("=" * 70)
    print("P(k = fixed) is k-WSS for MULTIPLE small p (universal small-prime WSS)")
    print("=" * 70)
    # for each k<=1024, which of {2,3,5,7,11,13} are k-WSS (by rules)?
    from collections import Counter
    combo = Counter()
    for k in range(2, 1025):
        ps = []
        if k % 4 == 0: ps.append(2)
        if k % 9 in {0, 4, 5}: ps.append(3)
        if k % 25 in set(Sp[5]): ps.append(5)
        if k % 49 in set(Sp[7]): ps.append(7)
        combo[tuple(ps)] += 1
    for c, n in combo.most_common(12):
        print(f"  k-WSS primes among {{2,3,5,7}} = {list(c)}: {n} values of k")

if __name__ == "__main__":
    main()
