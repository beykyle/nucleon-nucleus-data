# sigma_tot low-energy limits (E_low), per target

E_low is the energy from which a target's neutron total cross section is used by default. Below it, even an energy
average does not reduce the resonance structure to the level an optical model can describe. The method is in
[docs/METHODS.md](../docs/METHODS.md#sigma_tot-low-energy-limit-e_low); the values are
`decisions.E_LOW_TABLE` in [src/nn_corpora/decisions.py](../src/nn_corpora/decisions.py), applied by
`integral_curate.low_energy_limit`.

## How the table was made

- **Input.** A build with every sigma_tot point written down to the 10 keV floor (`decisions.E_LOW_WRITE_CUT` off,
  `scripts/build.py --no-e-low-write-cut`; not committed). A normal build writes points only from E_low / 2, so a
  refresh made on it could not move a limit down.
- **Sets.** Default-use sets of the target with at least 100 points, up to 30 MeV. Natural Ca is its own group (not
  pooled with 40Ca).
- **Averaging.** Lorentzian averages of half-width I(E) = max(f E, k D(E)), f = 0.05, k = 5 (D the s-wave level
  spacing), on edge-trimmed grids of independent energies; the fluctuation about a leave-one-out local reference,
  beyond statistics, in factor-2 energy bins (`nn_corpora.fluctuation`).
- **E_low.** The binned walk: from the top populated bin downwards, every bin with at least 3 averages must have a
  fluctuation <= X = 5 %. E_low is the lower edge of the last bin that passes.
- **Guard.** The energy from which I <= 0.3 E. Where a target has no usable average, its points are written from the
  guard and used by default from the smooth region (3 MeV in `elm`).
- **Cross-check.** The same walk on a conservative envelope, max(binned value + 1 sd, a smooth law fitted to the
  binned values).
- **Precision.** Read every value +-1 factor-2 bin. Points are written from E_low / 2 (one bin below) and used by
  default from E_low.

Settings string in the data (`regions.limit_details.source`): "5 %-of-E averages of the dense sigma_tot sets, from a
build with every point written to the 10 keV floor (f = 0.05, k = 5, X = 5 %); read +-1 factor-2 bin".

Columns of the per-target rows below (from the averaging diagnostic's output):

| column | meaning |
|---|---|
| f | averaging fraction (I = max(f E, 5 D)); f = 0.05 is the one applied, f = 0.10 a check |
| data from | lowest energy of the target's sets (MeV) |
| first average | first edge-trimmed average (MeV) |
| guard | energy from which I <= 0.3 E (MeV) |
| E_low (5 %) | the walk at X = 5 % (MeV) |
| envelope | the walk on the envelope (MeV), with the bin that stops it |
| E_low (10 %) | the walk at X = 10 % (MeV) |
| law crossing | where the smooth law crosses 5 % (MeV) |
| first passing bin | fluctuation in the lowest passing bin (%) |
| limiting bin | the bin below E_low that fails, or why the walk stops |
| fold bias | largest bias of the average itself between 3 and 20 MeV (%) |

## Summary

| target | E_low (MeV) | guard (MeV) | written from (MeV) | used by default from (MeV) |
|---|---|---|---|---|
| [208Pb](#208pb) | 1.28 | 0.322 | 0.64 | 1.28 |
| [206Pb](#206pb) | 1.28 | 0.183 | 0.64 | 1.28 |
| [natPb](#natpb) | 0.64 | 0.173 | 0.32 | 0.64 |
| [40Ca](#40ca) | 2.56 | 0.356 | 1.28 | 2.56 |
| [natCa](#natca) | 2.56 | 0.342 | 1.28 | 2.56 |
| [44Ca](#44ca) | 2.94 | 0.243 | 1.47 | 2.94 |
| [48Ca](#48ca) | none | 1.84 | 1.84 | 3 (smooth region) |
| [90Zr](#90zr) | 0.64 | 0.0376 | 0.32 | 0.64 |
| [natZr](#natzr) | 0.64 | 0.0168 | 0.32 | 0.64 |
| [natNi](#natni) | 1.28 | 0.101 | 0.64 | 1.28 |
| [58Ni](#58ni) | 1.28 | 0.101 | 0.64 | 1.28 |
| [64Ni](#64ni) | 3.25 | 0.224 | 1.625 | 3.25 |
| [88Sr](#88sr) | none | 0.12 | 0.12 | 3 (smooth region) |
| [112Sn](#112sn) | 3.89 | 0.01 | 1.945 | 3.89 |
| [120Sn](#120sn) | 0.04 | 0.0149 | 0.02 | 0.04 |
| [122Sn](#122sn) | 0.08 | 0.0267 | 0.04 | 0.08 |
| [124Sn](#124sn) | 2.56 | 0.0284 | 1.28 | 2.56 |
| [natSn](#natsn) | 0.02 | 0.010 | 0.01 (floor) | 0.02 |
| [144Sm](#144sm) | none | 0.013 | 0.013 | 3 (smooth region) |

"Written from" is max(E_low / 2, 10 keV), or max(guard, 10 keV) where E_low is none. Targets not listed get the
computed limit (5 D0 / 0.05 or the ENDF/B-VIII.1 resolved range, then the fluctuation boundary;
[other targets](#other-targets)).

## Heavy targets

### 208Pb

E_low 1.28 MeV, guard 0.322 MeV. The 0.64–1.28 MeV bin fluctuates 12.0 +- 2.1 %.

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.0103 | 0.316 | 0.322 | **1.28** | 1.28 (0.64–1.28: 14.1 +- 2.1 %) | 1.28 | 1.2 | 3.6 +- 0.6 | 0.64–1.28: 12.0 +- 2.1 % | 0.4 |
| 0.10 | 0.0103 | 0.316 | 0.322 | **1.28** | 1.28 (0.64–1.28: 14.9 +- 2.1 %) | 1.28 | 1.16 | 3.4 +- 0.9 | 0.64–1.28: 12.8 +- 2.1 % | 1.5 |

### 206Pb

E_low 1.28 MeV, guard 0.183 MeV. The 0.64–1.28 MeV bin fluctuates 7.3 +- 0.7 %. The envelope fails at the top
populated bin (5.12–10.2 MeV, 4.4 +- 1.3 % binned, 5.7 % envelope) because the diagnostic ignores default-use ranges
and so includes the Horen et al. set (10896002) above 3.25 MeV, where it is not used by default. That is not a
low-energy limit.

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.0103 | 0.186 | 0.183 | **1.28** | none (top bin fails, 5.8 %) | 0.32 | 0.48 | 1.4 +- 0.4 | 0.64–1.28: 7.3 +- 0.7 % | 0.4 |
| 0.10 | 0.0103 | 0.186 | 0.183 | **1.28** | none (top bin fails, 6.9 %) | 0.32 | 0.741 | 2.5 +- 0.6 | 0.64–1.28: 7.9 +- 0.7 % | 1.5 |

### natPb

E_low 0.64 MeV, guard 0.173 MeV. The 0.32–0.64 MeV bin fluctuates 12.0 +- 2.3 %.

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.01 | 0.38 | 0.173 | **0.64** | 0.64 (0.32–0.64: 14.4 +- 2.3 %) | 0.64 | 0.696 | 3.5 +- 0.9 | 0.32–0.64: 12.0 +- 2.3 % | 0.4 |
| 0.10 | 0.01 | 0.429 | 0.173 | **0.64** | 0.64 (0.32–0.64: 2 averages) | 0.64 | 0.818 | 4.3 +- 0.4 | 0.32–0.64: 2 averages | 1.5 |

### 40Ca

E_low 2.56 MeV, guard 0.356 MeV. The 2.56–5.12 MeV bin passes at 4.9 +- 0.8 %; the 1.28–2.56 MeV bin fluctuates
9.5 +- 2.6 %. The envelope walk gives 5.12 MeV (2.56–5.12 MeV: 5.7 +- 0.8 %), within one bin. Pooling the natural-Ca
sets with 40Ca gives 5.4 +- 0.4 % in the 2.56–5.12 MeV bin; that is natural Ca's own value ([natCa](#natca)).

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.822 | 1.06 | 0.356 | **2.56** | 5.12 (2.56–5.12: 5.7 +- 0.8 %) | 1.06 | 1.06 | 4.9 +- 0.8 | 1.28–2.56: 9.5 +- 2.6 % | 0.3 |
| 0.10 | 0.822 | 3.86 | 0.356 | **5.12** | 5.12 (2.56–5.12: 2 averages) | 5.12 | 3.86 | 1.4 +- 0.4 | 2.56–5.12: 2 averages | 1.0 |

### natCa

Applied: 2.56 MeV, the 40Ca value (natural Ca is 96.9 % 40Ca). Guard 0.342 MeV. Natural Ca as its own group gives
5.12 MeV (2.56–5.12 MeV bin 5.4 +- 0.4 %), one bin above; the 40Ca value is used for both files.

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.0401 | 0.464 | 0.342 | **5.12** | 5.12 (2.56–5.12: 5.8 +- 0.4 %) | 0.471 | 0.809 | 2.2 +- 0.2 | 2.56–5.12: 5.4 +- 0.4 % | 0.3 |
| 0.10 | 0.0401 | 0.464 | 0.342 | **5.12** | 5.12 (2.56–5.12: 6.5 +- 0.7 %) | 0.471 | 0.633 | 2.5 +- 0.3 | 2.56–5.12: 5.8 +- 0.7 % | 1.0 |

### 44Ca

E_low 2.94 MeV, guard 0.243 MeV. The only 44Ca set is Foster & Glasgow 10047103 (2.27–14.9 MeV). Its 2.56–5.12 MeV
bin fluctuates 3.3 +- 1.0 % (envelope 4.3 %) and the 5.12–10.2 MeV bin 1.0 %: the walk reaches the data start, and
E_low is raised to the first edge-trimmed average, 2.94 MeV.

### 48Ca

No E_low: no populated bin. The only low-energy set (Harvey, entry 12955, 0.2–0.58 MeV) lies below the guard,
1.84 MeV. Written from the guard, used by default from 3 MeV.

| f | data from | first average | guard | E_low (5 %) | envelope | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|
| 0.05 | 0.2 | none | 1.84 | **none** | none (no populated bin) | no populated bin | 0.3 |
| 0.10 | 0.2 | none | 1.84 | **none** | none (no populated bin) | no populated bin | 0.9 |

### 90Zr

E_low 0.64 MeV, guard 0.0376 MeV. The 0.32–0.64 MeV bin fluctuates 8.7 +- 1.6 %.

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.01 | 0.0426 | 0.0376 | **0.64** | 0.64 (0.32–0.64: 10.3 +- 1.6 %) | 0.32 | 0.444 | 3.5 +- 0.5 | 0.32–0.64: 8.7 +- 1.6 % | 0.2 |
| 0.10 | 0.01 | 0.0426 | 0.0376 | **0.32** | 0.32 (0.16–0.32: 8.9 +- 1.3 %) | 0.08 | 0.259 | 3.3 +- 0.7 | 0.16–0.32: 7.5 +- 1.3 % | 0.8 |

### natZr

E_low 0.64 MeV, guard 0.0168 MeV. The 0.32–0.64 MeV bin fluctuates 7.8 +- 2.3 %.

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.01 | 0.0233 | 0.0168 | **0.64** | 0.64 (0.32–0.64: 10.2 +- 2.3 %) | 0.32 | 0.111 | 1.2 +- 1.3 | 0.32–0.64: 7.8 +- 2.3 % | 0.2 |
| 0.10 | 0.01 | 0.0233 | 0.0168 | **0.32** | 0.64 (0.32–0.64: 8.5 +- 6.6 %) | 0.32 | 0.0233 | 1.9 +- 6.6 | 0.16–0.32: 12.0 +- 1.4 % | 0.9 |

### natNi

E_low 1.28 MeV, guard 0.101 MeV (58Ni D0; natural Ni is 68 % 58Ni). The 0.64–1.28 MeV bin fluctuates 7.6 +- 0.6 %.

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.097 | 0.228 | 0.101 | **1.28** | 1.28 (0.64–1.28: 8.2 +- 0.6 %) | 0.228 | 1.05 | 3.7 +- 0.4 | 0.64–1.28: 7.6 +- 0.6 % | 0.3 |
| 0.10 | 0.097 | 0.228 | 0.101 | **1.28** | 1.28 (0.64–1.28: 8.4 +- 0.8 %) | 0.228 | 0.276 | 2.4 +- 0.3 | 0.64–1.28: 7.6 +- 0.8 % | 1.0 |

### 58Ni

E_low 1.28 MeV, guard 0.101 MeV: the [natural Ni](#natni) value.

### 64Ni

E_low 3.25 MeV, guard 0.224 MeV: the start of the averaged sets' data (the walk reaches the data start).

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 2.5 | 3.25 | 0.224 | **3.25** | 3.25 (data start) | 3.25 | 3.25 | 1.7 +- 0.4 | data start | 0.2 |
| 0.10 | 2.5 | 4.3 | 0.224 | **5.12** | 5.12 (2.56–5.12: 1 average) | 5.12 | none | 1.8 +- 0.4 | 2.56–5.12: 1 average | 0.9 |

### 88Sr

No E_low, guard 0.12 MeV. The only dense 88Sr set (Koehler, 13742002) ends at 0.171 MeV, in resolved resonances
(D0 = 23.7 keV: I = 0.05 E covers 5 D0 only above about 2.4 MeV), and is set aside. No default-use set with at least
100 points remains. 88Sr is served by the natural Sr sets with composition weights.

### 112Sn

E_low 3.89 MeV, guard 0.01 MeV: the data start (no data between 0.01 and 2.56 MeV).

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 3.01 | 3.89 | 0.01 | **3.89** | 3.89 (data start) | 3.89 | 3.89 | 1.8 +- 0.2 | data start | 0.3 |
| 0.10 | 3.01 | 5.16 | 0.01 | **5.16** | 5.16 (data start) | 5.16 | none | 1.5 +- 0.4 | data start | 1.1 |

### 116Sn and 118Sn

No default-use set with at least 100 points: no table value. The computed limit applies
([other targets](#other-targets)).

### 120Sn

E_low 0.04 MeV, guard 0.0149 MeV. The 0.02–0.04 MeV bin has only 2 averages. The envelope fails at the top populated
bin (5.2 %): the smooth law comes from one short set and is degenerate; that is not a low-energy limit.

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.01 | 0.0303 | 0.0149 | **0.04** | none (top bin fails, 5.2 %) | 0.04 | 0.0303 | 2.8 +- 0.4 | 0.02–0.04: 2 averages | 0.3 |
| 0.10 | 0.01 | 0.0303 | 0.0149 | **0.04** | 0.04 (0.02–0.04: 2 averages) | 0.04 | none | 2.3 +- 0.5 | 0.02–0.04: 2 averages | 1.0 |

### 122Sn

E_low 0.08 MeV, guard 0.0267 MeV. The 0.04–0.08 MeV bin fluctuates 5.6 +- 2.0 %. The envelope gives 0.16 MeV, within
one bin.

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.0132 | 0.035 | 0.0267 | **0.08** | 0.16 (0.08–0.16: 5.8 +- 0.9 %) | 0.04 | 0.091 | 4.9 +- 0.9 | 0.04–0.08: 5.6 +- 2.0 % | 0.3 |
| 0.10 | 0.0132 | 0.035 | 0.0267 | **0.04** | 0.08 (0.04–0.08: 5.1 +- 1.1 %) | 0.04 | 0.0474 | 4.0 +- 1.1 | 0.02–0.04: 1 average | 1.0 |

### 124Sn

E_low 2.56 MeV, guard 0.0284 MeV. Carlton et al. (13605002) 0.16–0.32 MeV bin fluctuates 9.2 +- 1.5 %, and there are
no data at 0.32–2.56 MeV, so the walk stops at 2.56 MeV.

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.0143 | 0.0536 | 0.0284 | **2.56** | 2.56 (0.16–0.32: 10.7 +- 1.5 %) | 0.0536 | 0.0536 | 2.3 +- 0.7 | 0.16–0.32: 9.2 +- 1.5 %; no data 0.32–2.56 | 0.2 |
| 0.10 | 0.0143 | 0.0536 | 0.0284 | **5.12** | 5.12 (2.56–5.12: 0 averages) | 5.12 | 0.0536 | 1.7 +- 0.4 | 2.56–5.12: 0 averages | 1.0 |

### natSn

E_low 0.02 MeV, guard 0.010 MeV. The 0.01–0.02 MeV bin fluctuates 6.1 +- 1.3 %. Written from the 10 keV floor.

| f | data from | first average | guard | E_low (5 %) | envelope | E_low (10 %) | law crossing | first passing bin | limiting bin | fold bias |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.01 | 0.0125 | 0.01 | **0.02** | 0.02 (0.01–0.02: 7.4 +- 1.3 %) | 0.0125 | 0.0174 | 3.2 +- 0.7 | 0.01–0.02: 6.1 +- 1.3 % | 0.3 |
| 0.10 | 0.01 | 0.0143 | 0.01 | **0.02** | 0.02 (0.01–0.02: 2 averages) | 0.02 | 0.0143 | 2.1 +- 0.9 | 0.01–0.02: 2 averages | 1.0 |

### 144Sm

No E_low, guard 0.013 MeV. The top bin fluctuates 21 % (the Macklin et al. sets, entry 13587, which are set aside: the
oxygen of the Sm2O3 samples appears not subtracted, [composition evidence](composition.md#13587)). No default-use set
with at least 100 points remains.

## Light targets

The light targets are not in the table; their limits are set by rules in `decisions.py`
([docs/METHODS.md](../docs/METHODS.md#sigma_tot-low-energy-limit-e_low)). The diagnostic's rows for reference:

### 12C

The walk fails at the top populated bin (9.8 % at f = 0.05, 8.9 % at f = 0.10; E_low at X = 10 %: 5.12 MeV). 12C is
smooth potential scattering below its first resonance (2.08 MeV): points are kept down to the 10 keV floor, and the
resonances at 2.08–4.5 MeV, where the 5 %-of-E average fluctuates 4–16 %, are left out as a band. The same applies to
natural carbon.

### 16O

No default-use set with at least 100 points. Resonances extend to about 4.5 MeV (the 5 %-of-E average fluctuates
11–21 % at 0.4–4.4 MeV), and ENDF/B-VIII.1 gives LRU = 0 over its whole range, so the limit is set by hand at
4.5 MeV. The same applies to natural oxygen.

## Other targets

Targets not in the table (and not 12C or 16O) get the computed limit: the lower of 5 D0 / 0.05 (D0 from RIPL-3) and the
top of the ENDF/B-VIII.1 resolved-resonance range, then the fluctuation boundary of the dense sets above it
(`integral_curate.low_energy_limit`; the record's `regions.limit_reason` states which applied).
