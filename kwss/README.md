# k-Wall–Sun–Sun prime search (completed campaign, 2026-11-22)

Companion project, archived here in full. Summary:

* **14 NEW k-Wall–Sun–Sun primes discovered and multiply verified** — filling 11
  zeros of the A271782 table (Eric Chen's table, searched only to 2²² before):
  k = 65, 205, 431, 523, 555×2, 619, 646, 703×2, 854, 910, 937
  (see `data/NEW_PRIMES.md` for the exact values).
* 48 k-values proven to have no k-WSS prime below 2³² (44 bounds new).
* Pell–Wieferich (k=2) bound extended 10⁹ → 2³² with no new members.
* Structural theorems proved: the S_p residue-class structure of k-WSS primes,
  including a proof of Chen's empirical mod-36 rule (stated in OEIS without proof).
* Engine validated 1023/1023 against Chen's published lists; 0 canary warnings
  in 12.8 billion prime tests.

Deliverables: `report/MISSION_REPORT.md` (main), `report/OEIS_SUBMISSION.md`
(draft OEIS contribution), `data/NEW_PRIMES.md`, `data/campaign_results.json`
(verified results + near-WSS catalogs), `src/` (C + Python engines).
