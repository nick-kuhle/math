# Cube Hunt — distributed search for x³+y³+z³ = k

**Mordell's problem (1953):** which integers are sums of three integer cubes?
For every k ≢ ±4 (mod 9) a solution is expected to exist, but seven values below
1000 remain unsolved: **114, 390, 627, 633, 732, 921, 975**. The cases 33 and 42
fell in 2019 to Booker and Sutherland on a 500,000-PC volunteer grid — the case
42 solution was covered by *Quanta Magazine*, *New Scientist* and *Newsweek*.

This repository is the open, distributed continuation of that hunt.

## Join the hunt (CPU, 2 minutes)

```bash
git clone https://github.com/nick-kuhle/math
cd math/cubes
python3 client/node.py            # builds the kernel, then crunches tasks
```

Requirements: Python 3.8+, gcc, ~100 MB RAM. Ctrl-C stops gracefully.
Your node id is generated on first run. Optional: auto-upload results to the
public record (needs a GitHub fine-grained PAT with **Issues: Read & Write** on
this repo — create at Settings → Developer settings → Fine-grained tokens):

```bash
GITHUB_TOKEN=github_pat_xxx python3 client/node.py --submit
```

GPU clients are on the roadmap (the point-test is GPU-friendly; v2 milestone).

## What your machine actually computes

The Booker–Sutherland *fold*: with s = x+y and v = x−y the equation becomes
`v² = (4(k−z³) − s³)/(3s)` — a 2-dimensional search over (d, z) with
d = |s|, R = |z|/d ∈ [3.4, 64]. Per d the kernel factors d, computes cube roots
of k mod d′, and walks the admissible z progressions through a 15-prime
quadratic-residue filter before an exact 256-bit square test. Pure integer
arithmetic; every hit is independently re-verified in the kernel AND centrally
by the maintainers before publication.

## Honest odds (read this)

Expected number of solutions with height ≤ B is ρ(k)·ln B (Heath-Brown/Booker–Sutherland);
for k=627 ρ = 0.130. **One CPU-year buys on the order of 10⁻⁷ of an expected hit
in our region.** What every contributor gets regardless of luck:

* certified, non-overlapping coverage of a 70-year-old open problem, permanently
  recorded with your node's credit;
* the possibility — equal per unit compute for everyone — of being the one whose
  block contains the solution.

## Target priority

| k | ρ_sol | status |
|---|-------|--------|
| 627 | 0.1296 | **active** — highest density of all open cases |
| 633 | 0.0797 | queued |
| 732 | 0.0631 | queued |
| 114 | 0.0585 | queued (external project also active on 114) |
| 921 / 975 / 390 | 0.044 / 0.039 / 0.033 | queued |

Region V1 (d > 1.4815×10¹⁸, R ∈ [3.4, 64]) is provably disjoint from every
published and volunteer search — see `report/KNOWN_STATE.md` for the full
coverage map and literature.

## Repository map

```
cubes/            this project (kernel, client, tasks, results, reports)
kwss/             completed companion project: 14 NEW k-Wall-Sun-Sun primes
                  (OEIS A271782 table fills), structure theorems, validated engine
```

## Integrity

* Kernel regression suite (`src/validate.py`): recovers all 7 published
  deep-search solutions exactly — 7/7 PASS (`report/VALIDATION.md`).
* Every verdict is dual-verified (kernel u256 + Python bigint).
* Work-unit manifests carry counters; ~2% of tasks are silently re-run for
  fault detection; results are auditable in git forever.

MIT licensed. Questions → open an issue.
