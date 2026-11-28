#!/usr/bin/env python3
"""Regression suite: the kernel must re-find all 7 published deep-search solutions,
then every hit is re-verified with independent Python bigint arithmetic."""
import json, subprocess, sys, os, glob

SOLS = {
 3:   (569936821221962380720, -569936821113563493509, -472715493453327032, 108398887211, 4360888.8),
 33:  (8866128975287528, -8778405442862239, -2736111468807040, 87723532425289, 31.19),
 42:  (-80538738812075974, 80435758145817515, 12602123297335631, 102980666258459, 122.4),
 165: (-385495523231271884, 383344975542639445, 98422560467622814, 2150547688632439, 45.8),
 579: (143075750505019222645, -143070303858622169975, -6941531883806363291, 5446646397052670, 1274.5),
 795: (-14219049725358227, 14197965759741571, 2337348783323923, 21083965616656, 110.9),
 906: (-74924259395610397, 72054089679353378, 35961979615356503, 2870169716257019, 12.5),
}
os.makedirs('data', exist_ok=True)
fails = 0
for k, (x, y, z, d0, R0) in sorted(SOLS.items()):
    outdir = f'data/regr_k{k}'
    subprocess.run(['rm', '-rf', outdir], check=True)
    lo, hi = d0 - 5, d0 + 5
    R0 = abs(z) / d0          # exact ratio, no hand rounding
    rlo, rhi = R0 * 0.999, R0 * 1.001
    r = subprocess.run(['/tmp/cubes_search', '--k', str(k), '--dlo', str(lo), '--dhi', str(hi),
                        '--rlo', f'{rlo:.4f}', '--rhi', f'{rhi:.4f}', '--outdir', outdir, '--block', '11'],
                       capture_output=True, text=True, timeout=600)
    hits = []
    p = f'{outdir}/hits.jsonl'
    if os.path.exists(p):
        for line in open(p):
            if line.strip(): hits.append(json.loads(line))
    want = sorted([abs(x), abs(y), abs(z)])
    found = any(sorted([abs(int(h['x'])), abs(int(h['y'])), abs(int(h['z']))]) == want for h in hits)
    # dual-method: independent bigint re-verification of every hit
    allv = all(int(h['x'])**3 + int(h['y'])**3 + int(h['z'])**3 == k for h in hits)
    status = 'PASS' if (found and allv) else 'FAIL'
    if status == 'FAIL': fails += 1
    print(f"  k={k:>4}  hits={len(hits):<3} recovered={found}  hits-verify={allv}  [{status}]")
print(f"\n{7-fails}/7 published solutions recovered and verified.")
sys.exit(1 if fails else 0)
