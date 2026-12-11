# σ_tot low-energy limits (E_low): refresh at the final curation head (2026-12-11)

Method: `diagnostics_s4/averaging/REPORT.md` revision 2 (reviewed, re-checked 12-10), unchanged. Inputs:

- One scratch build of `notebooks/elm/neutron_total.ipynb` at 9a630f9 with `elm_integral.E_LOW_WRITE_CUT` off (env
  `NN_E_LOW_WRITE_CUT=0`). Every point is written down to the 10 keV floor (slurm 22747255; worktree
  `/mnt/gs21/scratch/beyerkyl/nnd-s4-elow`, not committed). Before this, points were written only down to E_low / 2, so a
  refresh could not move a limit down. For example, 124Sn Carlton 13605002 at 0.16–0.32 MeV was not written.
- The diagnostic's own scripts, copied to `/mnt/gs21/scratch/beyerkyl/s4elow/averaging/scripts`. Two edits were made:
  the data path is read from `AVG_NND`, and an envelope column was added. Run as slurm 22747290.
- Settings: f = 0.05, k = 5, X = 5 %; edge-trimmed grids; the leave-one-out estimator; natural Ca as its own group;
  default-use sets with ≥ 100 points, ≤ 30 MeV.
- E_low is the binned walk: walk down from the top populated bin, and every bin with ≥ 3 averages must have
  fluct ≤ X.
- Cross-check: the same walk on the conservative envelope max(binned + 1 sd, smooth law) from the rev-2 re-check.
- Read every value ±1 factor-2 bin.

| target | old (code at 0195904) | **new E_low (MeV)** | envelope walk | limiting bin below (binned) | change |
|---|---|---|---|---|---|
| 208Pb | 1.28 | **1.28** | 1.28 | 0.64–1.28: 12.0 ± 2.1 % | — |
| 206Pb | 0.754 | **1.28** | none¹ | 0.64–1.28: 7.3 ± 0.7 % | up: 0.754 was the written-data start |
| natPb | 0.64 | **0.64** | 0.64 | 0.32–0.64: 12.0 ± 2.3 % | — |
| 40Ca | 2.56 (Kyle) | **2.56** | 5.12 | 1.28–2.56: 9.5 ± 2.6 % (2.56–5.12 passes at 4.9 ± 0.8 %) | the walk now gives Kyle's ~2.5 itself |
| natCa | 2.56 (= 40Ca) | **2.56** (Kyle 12-11; own group 5.12) | 5.12 | 2.56–5.12: 5.4 ± 0.4 % | applied at the 40Ca value (`NATCA_AT_40CA_VALUE = True`) |
| 48Ca | none | **none** | none | no populated bin | — |
| 90Zr | 0.64 | **0.64** | 0.64 | 0.32–0.64: 8.7 ± 1.6 % | — |
| natZr | 0.471 | **0.64** | 0.64 | 0.32–0.64: 7.8 ± 2.3 % | up: 0.471 was the written-data start |
| natNi | 1.28 | **1.28** | 1.28 | 0.64–1.28: 7.6 ± 0.6 % | — |
| 64Ni | 3.25 | **3.25** | 3.25 | data start | — |
| 88Sr | none | **none** | — | no set (Koehler set aside) | — |
| 112Sn | 3.89 | **3.89** | 3.89 | data start | — |
| 120Sn | 0.04 | **0.04** | none¹ | 0.02–0.04: 2 averages | — |
| 122Sn | 0.08 | **0.08** | 0.16 | 0.04–0.08: 5.6 ± 2.0 % | — (envelope within ±1 bin) |
| 124Sn | 2.56 | **2.56** | 2.56 | Carlton 0.16–0.32: 9.2 ± 1.5 %; gap 0.32–2.56 | — (now from Carlton's own points) |
| natSn | 0.02 | **0.02** | 0.02 | 0.01–0.02: 6.1 ± 1.3 % | — |
| 144Sm | none | **none** | — | no set ≥ 100 points (Macklin sets aside) | — |

¹ The envelope fails at the top populated bin. For 206Pb this is 5.12–10.2 MeV at 4.4 ± 1.3 % → 5.7 %; the diagnostic
ignores default-use ranges, so it includes Horen above 3.25 MeV. For 120Sn the law comes from one short set and is
degenerate. Neither failure is a low-energy limit.

The new table matches revision 2 except for 40Ca: its walk now passes 2.56–5.12 MeV at 4.9 %. Revision 2 pooled
the natural-Ca sets (Johnson 10721 and others) with 40Ca and got 5.4 ± 0.4 %. That is now natural Ca's own value. The two 12-10 lowerings (206Pb 0.754, natZr 0.471) came from the write cut. The walk ended at the lowest
written point and passed it vacuously as "data start". With every point written, they return to 1.28 and 0.64.

Applied as `elm_integral.E_LOW_TABLE` (section "E_low refresh at the final curation head", switch `E_LOW_REFRESH_1211`).
Points are written from E_low / 2 and used by default from E_low.
