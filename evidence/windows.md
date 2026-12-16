# Energy windows W_ang and W_int: evidence for `spec/windows.csv`

Each row of `spec/windows.csv` names one section below in its `evidence` column. The numbers come from
`scripts/windows_evidence.py` (its `--json` output holds every bin); `--check` compares the table with them.
The heavy values carried over from the averaging diagnostic are documented in [e_low.md](e_low.md).

## Definitions

- **W_ang**: the energies at which no angular data are used (elastic dσ/dΩ, σ/σ_R, A_y). An angular distribution
  whose energy lies inside is excluded whole.
- **W_int**: the energies at which no angle-integrated data are used (σ_tot for neutrons, σ_R for protons). Every
  edge of W_int is a data edge for the energy averages. For neutrons W_int lies inside W_ang; for protons the two are
  equal (σ_R(p) points are single-energy measurements).
- **Check band** (`W_ang_check`, `W_int_check`): the upper part of a window whose edge is borderline. Data in it are
  not used for training; they form the check group. Precedence: excluded > check > use.
- A window `lo-hi` holds lo ≤ E < hi; `floor` is the 10 keV floor below which nothing is written.
- `write_from_MeV` (three rows): the energy from which σ_tot is written where no low-energy average is usable, the
  guard I(E) ≤ 0.3 E of the averaging width.
- `source`: `data` (the edge comes from measured fluctuation or structure), `model` (an evaluated resolved-resonance
  range or level spacing, or TALYS), `default` (a rule where no data decide), `data end` (structure persists to the
  end of the data, so the edge is where the data stop). It describes the window's top edge.

## Method

**Averages.** The target's used σ_tot sets with at least 100 points at ≤ 30 MeV are averaged with the B2 kernel
(`nn_corpora.averaging`): a Lorentzian of half-width I(E), truncated at 3I, interval weights, on an edge-trimmed grid
spaced 2I. Two widths:

- I_int = max(0.05 E, 5 D(E)), D the compound-level spacing: the width of the angle-integrated averages; it sets W_int.
- I_ang = 0.01 E: about the stated energy spread of the angular data (median 0.6–1.4 % of E for neutrons, less for
  protons); it sets W_ang. σ_tot at this width is a lower bound on the structure of elastic angular data, whose
  compound part is not diluted by the direct part at back angles.

**Fluctuation.** Each average is compared with a leave-one-out reference; per energy bin the fluctuation beyond
statistics is fluct² = (⟨r²⟩ − ⟨s²⟩)/⟨1 + ρ⟩, with a standard deviation from the delta method. Two references:

- **Estimator A** (targets with A ≥ 24): the KD03 σ_tot.
- **Estimator C** (A < 24): a least-squares cubic spline of the target's own pooled σ_tot in ln E, one knot per
  factor 2. KD03's shape does not fit light targets, and A is biased upward there.

The other estimator is shown alongside. Bins: factor 2 (…, 1.28, 2.56, 5.12, 10.24, 20.48 MeV) and quarter-octave
(factor 2^(1/4)).

**Walk.** Start at the top bin below 20 MeV and walk down. Every bin with at least 3 averages must fluctuate ≤ X = 5 %.
The edge is the lower edge of the last bin that passes (the upper edge of the top bin if that fails). An edge is
**borderline** when its failing bin is within one standard deviation of X (fluct − sd ≤ X), or, for targets with
A ≥ 24, when estimator C's value in that bin is within one standard deviation of X (C passing included). For A < 24
estimator A is not consulted, since KD03's misfit biases it upward there. The wider edge then bounds the window, and
the band down to the narrow edge (where the walk would stop if that bin passed) is the check band.

**Quarter-octave edge.** The walk on quarter-octave bins, from the top down to the factor-2 walk's deciding bin,
stopped only by a bin that fails by more than one standard deviation (for A ≥ 24 in estimator C as well); the
factor-2 edge where none does. `--check` reports it beside the factor-2 edge. Where the two differ, the row is listed
under "Departures from the walk".

**Write cut.** Where a W_int has a check band, σ_tot averages are written from half the check band's lower edge (or
the floor); otherwise from half the window's top.

**Pools.** In elm_light a natural element and its most abundant isotope use one identical pool, the sets of both
files (they share their windows); another light isotope without dense sets uses that pool too, for both windows. In
elm an isotope uses its own sets. Where it has none and is at least 5 % of the natural element, the natural
element's sets are its proxy for W_ang only; its W_int stays its own computed limit (n-computed), because another
composition's σ_tot does not say where the isotope's own σ_tot averages are usable. This holds for 116Sn, 118Sn and
94Zr alike.

**TALYS compound-elastic fraction** (supporting evidence only): per angular record, Σ|CE| / Σ|measured| over its
angles; the median per bin, over the records the row applies to (natural-sample records coded in an isotope's file
count for the natural element's row, not the isotope's). A light-proton system without dense data gets the default
floor-10.24.

**Carried over.** The heavy W_int values of the averaging diagnostic are kept unless the evidence moves them. The
written data begin one bin below those values, so the walk is only a consistency check there. Limits computed today
from the evaluated resolved-resonance range or the level spacing are kept with source `model`.

Values below are in %, "value±sd (n)" with n the number of averages.

## Heavy neutrons

### n-ca

natCa and 40Ca (one row set). W_ang floor-5.12; W_int floor-2.56 with check 1.28-2.56.

- I_ang, A: natCa 13.9±0.9 at 1.28–2.56, 6.3±0.2 (280) at 2.56–5.12, 1.9 at 5.12–10.24 (C 9.9, 5.8±0.2, 2.2). 40Ca
  16.6±1.5, 6.0±0.7 (35), 1.6 (C 11.7, 5.6±0.6). Not borderline.
- I_int, A: natCa 8.1±1.9 at 1.28–2.56 (C 4.8±0.6 passes: borderline), 4.6±0.3 at 2.56–5.12. The 1.28–2.56 value
  comes from two averages at 1.51 MeV whose reference has two points below them (−26 % and −24 %); without them A is
  4.8±0.4. Borderline either way: check band 1.28–2.56, so σ_tot is written from 0.64 (half the check band's lower
  edge). 40Ca shares natCa's rows: its own 1.28–2.56 bin has 2 averages, 4.9±0.8 at
  2.56–5.12.
- TALYS CE 0.41 at 2.56–5.12, 0.004 at 5.12–10.24.

### n-ni

natNi. W_ang floor-2.56 with check 1.28-2.56; W_int floor-1.28 with check 0.64-1.28.

- I_ang, A: 12.1±0.7 at 0.64–1.28, 5.1±0.3 (241) at 1.28–2.56 (C 5.3±0.3), 2.8 at 2.56–5.12. Borderline: check band
  1.28–2.56.
- I_int, A: 9.5±0.8 at 0.64–1.28 (C 4.4±0.4 passes: borderline), 3.4 at 1.28–2.56. Check band 0.64–1.28; σ_tot
  is written from 0.32.

### n-pb

natPb, 206Pb, 208Pb.

- natPb: I_ang A 7.9±0.9 at 0.64–1.28 (C 7.1±0.7), 4.6 at 1.28–2.56: W_ang floor-1.28. I_int A 12.6±3.0 at
  0.32–0.64, 3.5 at 0.64–1.28: W_int floor-0.64.
- 208Pb: I_ang A 10.1±1.1 at 1.28–2.56 (C 10.7±1.3), 3.0 at 2.56–5.12: W_ang floor-2.56. I_int A 7.1±1.7 at
  0.64–1.28, 2.4 at 1.28–2.56: W_int floor-1.28.
- 206Pb: I_ang A 5.3±0.6 at 0.64–1.28, ≤ 2.7 at 1.28–5.12: W_ang floor-1.28 (W_int floor-1.28). The 5.12–10.24 bin
  (A 5.3±0.6, C 4.6±0.4) comes from one set: 10896002 gives 8.5 there, 10047091 and 11497030 give 1.7 and 1.1; set
  scatter, not structure (no compound fluctuation survives at 5–10 MeV in Pb).

### n-sn

natSn, 116Sn, 118Sn, 120Sn, 122Sn (estimator A).

- natSn: I_ang 9.3±0.9 at 0.01–0.02, 7.8±1.3 at 0.02–0.04, 4.5±0.9 at 0.04–0.08 (C 7.5±1.1 and 4.6±0.9): W_ang
  floor-0.04. I_int 6.1±1.3 at 0.01–0.02 (C 4.8±1.2; borderline), 3.2 at 0.02–0.04: W_int floor-0.02 with check
  0.01-0.02 (the whole window above the floor). σ_tot is written from the floor.
- 116Sn, 118Sn: no dense set; natSn is the proxy for W_ang only: floor-0.04. W_int is each isotope's own computed
  limit (n-computed), since natSn's σ_tot does not say where an isotope's σ_tot averages are usable: 116Sn 0.03, 118Sn
  below the floor, so no W_int.
- 120Sn (Carlton 10639005, 0.020–0.120 MeV): I_ang 6.7±0.7, 7.0±0.8, 10.2±2.3 in its three bins: structure to the
  end of the set, W_ang floor-0.16 (`data end`). I_int 2.8 at 0.04–0.08, 3.4 at 0.08–0.16: W_int floor-0.04.
- 122Sn (Carlton 13148002, 0.040–0.309 MeV): I_ang 15.1±2.7, 9.9±0.9, 7.5±0.9: W_ang floor-0.32 (`data end`). I_int
  4.7±1.5 at 0.08–0.16, 3.0 at 0.16–0.32: W_int floor-0.08.
- Above the ends of the 120Sn and 122Sn sets, natSn passes (≤ 3.4 at 0.08–0.32).

### n-sr86

86Sr: one set, 14261002, 0.030–0.740 MeV (14261003 is excluded for unknown composition).

- I_int, A: 8.1±2.4 (4 averages) at 0.04–0.08, 3.8 at 0.08–0.16. C 6.1±1.9: borderline. W_int floor-0.08, with the
  band down to today's limit 0.03 as the check band.
- I_ang, A: 15.1, 13.6, 7.8, 9.2, 6.4±0.5, 6.9±1.5 from 0.02 to 1.28 MeV: every bin fails, so W_ang ends where the
  data end (floor-1.28, `data end`).

### n-zr

natZr, 90Zr, 92Zr, 94Zr.

- 90Zr: I_ang A 12.3±0.9 at 0.32–0.64, 7.0±0.5 at 0.64–1.28 (C 6.9±0.6), 3.1 at 1.28–2.56: W_ang floor-1.28. I_int
  A 5.7±1.4 at 0.32–0.64 (within 1 sd: borderline; C 5.0), 3.2 at 0.64–1.28: W_int floor-0.64 with check 0.32-0.64;
  σ_tot is written from 0.16.
- natZr: the walk passes from the written data start 0.32 (I_ang 4.2 at 0.64–1.28). W_int floor-0.64 (carried over;
  the averaging diagnostic's 0.32–0.64 bin fluctuated 7.8±2.3 with the data written to the floor).
- 92Zr (10225020, 10468005): the first edge-trimmed average is at 0.59 MeV, so nothing below 0.64 can be averaged:
  W_int floor-0.64. I_ang A 5.3±1.0 at 0.32–0.64 (C 2.5±0.7; borderline), 3.7 at 0.64–1.28: W_ang floor-0.64 with
  check 0.32-0.64 (no angular records there).
- 94Zr: no dense set. W_ang floor-0.64 from natZr's window; W_int the computed limit 0.0894.

### n-data-start

44Ca, 64Ni, 112Sn: one dense set each, smooth from its first edge-trimmed average. 124Sn: three sets from 1.28 MeV.

- 44Ca, Foster 10047103 (2.27–14.9 MeV): I_int A 3.3±1.0 at 2.56–5.12; I_ang 4.3±0.6 at 2.56–5.12 (C 3.5). Window
  floor-2.94, the first trimmed average.
- 64Ni, 14661006 (2.50–29.7 MeV): I_ang 3.6±0.5 at 2.56–5.12. Window floor-3.25.
- 112Sn, 14661004 (3.0–29.7 MeV): I_ang 1.1 at 2.56–5.12. Window floor-3.89.
- 124Sn, 14661003 (3.0–29.7 MeV), Harper 12791006 (1.28–4.98 MeV, 23 points) and Musaelyan 41005031 (1.30–2.07 MeV, 8
  points), all three in the pool (the two short sets are below the pool's 100-point minimum, so they were averaged
  with it lowered to 5 for this system): I_int 0.0±0.6 % at 1.28–2.56 (4 averages), 1.9±0.6 at 2.56–5.12; I_ang
  0.0±0.6 at 1.28–2.56 (10 averages), 2.4±0.2 at 2.56–5.12. Both walks pass to the data start. Window floor-1.28,
  `data end`: Carlton 13605002 at 0.16–0.32 MeV fluctuates 9.2±1.5 to its end, and there are no data at
  0.32–1.28.

### n-guard

48Ca, 88Sr, 144Sm: no usable low-energy average. σ_tot is written from the guard I ≤ 0.3 E (1.84, 0.12, 0.013 MeV)
and used from the heavy smooth region, 3 MeV.

- 48Ca: Harvey 12955 (0.2–0.58 MeV) lies below the guard.
- 88Sr: Koehler 13742 ends at 0.17 MeV. natSr (2.27–14.8 MeV) passes from its start.
- 144Sm: the Macklin sets' top bin fluctuates 21 %.

### n-computed

Ba, Mo, natSr, 148Sm, and the W_int of 116Sn, 118Sn and 94Zr. Today's computed limit is kept: the top of the
ENDF/B-VIII.1 resolved-resonance range, or 5 D0 / 0.05 where lower.

- natBa (10047060, from 2.25 MeV): ≤ 2.3 % at both widths; window floor-0.14.
- natMo (from 0.10 MeV): ≤ 3.2 % at both widths. natMo floor-0.032, 92Mo floor-0.04, 94Mo floor-0.02. The
  Lambropoulos 5–7 % scatter in 92Mo and 94Mo is measurement scatter, not structure.
- natSr (10047104, from 2.27 MeV): ≤ 2.7 %; window floor-0.95.
- 148Sm: the resolved range ends at 0.9 keV, below the floor; no window.

## Light neutrons

### n-c

natC and 12C (estimator C; the sets are split at 2.0 MeV).

- No 13C level lies between the neutron threshold and the 2.078 MeV resonance. High-resolution σ_tot rises from
  2.04–2.05 MeV (1.03 times a smooth fit at 2.05 MeV, 2.2 at 2.07). The in-use Gkatis and Pirovano points at
  2.045–2.075 MeV lie on the resonance. Below 2.0 MeV σ_tot is smooth potential scattering and stays in use.
- I_int: 0.3–1.4 at 0.08–2.0 MeV, 9.1±0.4 (151) at 5.12–10.24, 0.0±1.6 at 10.24–20.48: W_int 2-10.24.
- I_ang, factor 2: 23.0±0.6 at 5.12–10.24, 5.3±0.4 at 10.24–20.48 (borderline). Quarter-octave: 7.8±0.6 at
  10.24–12.18, 5.0±0.5 at 12.18–14.48, ≤ 2.6 above (A 7.9±0.6, 3.7±0.6). The structure ends at 12.2 MeV: W_ang 2-12.2.
- Elastic excitation functions at 5–10 MeV show 12–25 % structure (Gkatis 23664002, Pirovano 23365002, Perey
  10609002, Galati 10174002, Ramirez 14784003). TALYS CE 0.50 at 5.12–10.24, 0.06 at 10.24–20.48.
- The lowest bins (10–17 keV, I_int) fluctuate 9–13 % on 4–8 averages at the floor, where the sets start; they lie
  below the walk.

### n-o

natO and 16O (estimator C). Data written from 4.5 MeV.

- I_ang, factor 2: 14.3±0.8 at 5.12–10.24, 6.6±0.4 at 10.24–20.48. Quarter-octave: 10.8±0.5 at 10.24–12.18 (each of
  the dense sets 10–12 %), 1.3±0.2 at 12.18–14.48, 4.7 and 3.1 above. W_ang floor-12.2: the factor-2 bin fails
  because of its lowest quarter only, and floor-20.48 would remove the 14 and 20 MeV 16O(n,n) data in a region
  that passes.
- I_int, factor 2: 4.0±0.4 at 5.12–10.24, 3.9±0.3 at 10.24–20.48 (A 10.3 and 7.3, KD03 misfit). Quarter-octave
  5.6±0.4 at 8.61–10.24 and 5.1±0.6 at 10.24–12.18, ≤ 3.4 above. W_int floor-12.2 with the marginal band 10.24-12.2
  as check band.
- Schouky 20955 (excluded, 4 angles) shows 15–25 % structure at 2.6–6.2 MeV. TALYS CE 0.36 at 5.12–10.24, 0.06 at
  10.24–20.48.

### n-o18

18O: one set, Pruitt 14661009 (3.15–29.7 MeV), estimator C.

- I_ang: 8.6±1.1 at 2.56–5.12, 8.9±1.3 at 5.12–10.24, 2.9 at 10.24–20.48: W_ang floor-10.24.
- I_int: 1.1 at 5.12–10.24, 0.8 above; the first edge-trimmed average is at 5.98 MeV: W_int floor-5.12.
- Koehler 12968002 (in use, 5.07–7.45 MeV) shows ≥ 12 % structure. TALYS CE 0.23 at 5.12–10.24.

### n-ne

natNe and 20Ne: one set, 23755005 (2.2–12.0 MeV), estimator C.

- I_int: 7.0±1.6 at 2.56–5.12, 3.3 at 5.12–10.24: W_int floor-5.12.
- I_ang: 19.2±3.6 at 2.56–5.12, 5.6±0.6 at 5.12–10.24 (A 7.9±0.7): W_ang floor-10.24.
- TALYS CE 0.22 at 2.56–5.12, 0.11 at 5.12–10.24.

### n-mg

natMg, 24Mg, and 26Mg (natMg proxy), estimator A.

- I_int: 8.0±0.6 at 2.56–5.12 (C 8.2±0.5), 4.4 at 5.12–10.24: W_int floor-5.12.
- I_ang: 7.9±0.6 at 5.12–10.24 (C 7.3±0.5), 3.5 at 10.24–20.48: W_ang floor-10.24.

### n-si

natSi and 28Si, estimator A.

- I_int: 9.7±0.7 at 2.56–5.12 (C 7.4±0.5), 2.8 at 5.12–10.24: W_int floor-5.12.
- I_ang: 7.4±0.3 at 5.12–10.24 (C 7.3±0.3), 2.4 at 10.24–20.48: W_ang floor-10.24. Quarter-octave: the structure ends
  near 7.2 MeV (C 3.6 at 7.24–8.61, 2.3 at 8.61–10.24), so 10.24 is one sub-bin conservative; 10.24–14.5 MeV passes
  (≤ 2.2), so W_ang does not extend to 14 MeV.
- Kinney 10573004 (1.75–3 MeV) 34 %, Schouky 20955 23 % at 5–6 MeV, Grimes 10012 10 % at 8–10 MeV and 8–9 % at
  10–14 MeV (below the 10 % structure level). TALYS CE 0.29 at 2.56–5.12, 0.17 at 5.12–10.24, 0.01 above.

### n-s

natS, 32S, and 34S (natS proxy), estimator A.

- I_int: 12.3±2.0 at 1.28–2.56, 7.2±1.1 at 2.56–5.12 (C 6.7±0.8), 1.9 at 5.12–10.24: W_int floor-5.12.
- I_ang: 10.7±0.7 at 2.56–5.12, 4.2±0.3 at 5.12–10.24: W_ang floor-5.12. TALYS CE 0.04 at 5.12–10.24.

### n-ar

natAr and 40Ar (13501002, 13501003), estimator A.

- I_int: 5.7±0.5 (4 averages) at 1.28–2.56; C 3.0±0.6 passes: borderline. W_int floor-2.56 with check 1.28-2.56.
- I_ang: 13.9±1.4 at 1.28–2.56, 5.4±0.7 at 2.56–5.12 (C 5.0±0.7): borderline. W_ang floor-5.12 with check 2.56-5.12.
- TALYS CE 0.015 at 5.12–10.24.

## Protons

### p-heavy

The elm protons: no window. TALYS CE ≤ 0.09 above 5 MeV (≤ 0.03 above 10 MeV). The corpus has no fine-grid heavy
(p,p) excitation function. Isobaric-analogue resonances (208Pb near 14–18 MeV) were not examined: no data resolve them
and TALYS does not contain them.

### p-light-default

Light targets without fine-grid proton data in 5–10 MeV that show structure (14C, 18O, 30Si, 32S, 34S, natS, 40Ar,
natAr, and natSi and 28Si above 5 MeV): the light-proton default floor-10.24, consistent with their neutron windows.

- TALYS CE: 18O 0.07 at 5.12–10.24; natS and 32S 0.15 at 5.12–10.24 (Gubin F0869005 shows no structure on 8 energies);
  34S 0.19; 28Si 0.16 at 2.56–5.12, 0.10 (4 records) at 5.12–10.24; 40Ar none below 20 MeV.
- Si: Becker D0554002 17 % at 1.3–2.6 MeV, Maragkos O2559002 8 % at 2.6–5 MeV.

### p-light-data

natMg, 24Mg, 26Mg, natNe, 20Ne: elastic excitation functions resolve structure in 5.12–10.24 MeV.

- Mg: Prior C0075002 18 % at 2.6–5 MeV and 9 % at 5–10 MeV (successive differences, a lower bound); 26Mg Doukellis
  C0733003 14 % at 5–10 MeV. TALYS CE 0.27 at 2.56–5.12, 0.18 at 5.12–10.24 (24Mg), 0.14 (26Mg).
- Ne: Lambert D0329003 20 % at 2.6–5 MeV, Hulubei F0996002 33 % at 5–10 MeV. TALYS CE 0.21, 0.12.

### p-c-o

natC, 12C, natO, 16O: floor-20.48 with check band 10.24-20.48 (W_ang = W_int).

- Below 10.24 MeV: 12C Mazzoni O0852002 and Salomonovic F0571003 18–24 % at 1.3–2.6 MeV; 16O Kokkoris O2575002
  12 % at 5–10 MeV (72 energies).
- At 10.24–20.48 MeV the back-angle excitation functions oscillate on a 1–3 MeV scale, which a smooth optical
  potential cannot produce at these energies. 16O Daehnick D0498002 at 162°: σ/σ_R 125 → 47 → 65 → 20 over 14–19 MeV.
  12C Cook D1006004 11 %, Peelle O0550002 10 %, Daehnick D0511002 5 % (successive differences, lower bounds).
- TALYS CE at 10.24–20.48: 12C 0.10, 16O 0.06. Neither CE nor successive differences detect the structure reliably
  (16O 2.56–5.12 scores CE 0.10 in a bin with factor-15 swings), so the two targets are decided together.
- Borderline: the band 10.24-20.48 holds the 12C pp data at 14 and 19.4 MeV (Peelle) and the 16O pp data at 13.9 and
  19.2 MeV; they go to the check group.

### elm-test

- Inverse-kinematics σ_R (≥ 30 MeV per nucleon): no window.
- Th and U (natural and isotopes): floor-10, the start of the spherical-model test range for deformed actinides.
- natSm: the level spacing is far below the floor; no window.

## Departures from the walk

`--check` judges every window against the factor-2 walk, its check band, and the quarter-octave edge. Each value it
does not pass is listed here, by kind.

### Factor-2 walk

The table's window or check band differs from the factor-2 walk's, on purpose:

- `elm/Ca_0/n` `W_int`: with the two-sided leave-one-out reference the KD03-template estimator passes the 1.28–2.56 MeV
  bin (4.7 ± 0.4 %); the self-template estimator gives 5.0 ± 0.6 %, within 1 sd of 5 %, so the bin is borderline and
  stays a band (n-ca).
- `elm/Ca_40/n` `W_int`: 40Ca shares natCa's rows (n-ca); its own 1.28–2.56 bin has 2 averages, so its walk passes
  to the data start.
- `elm/Ca_44/n` `W_int`, `elm/Ni_64/n` `W_int`, `elm/Sn_112/n` `W_int`: the window ends at the set's first
  edge-trimmed average (n-data-start); the walk's edge is the bin edge below it.
- `elm/Zr_0/n` `W_int`, `elm/Zr_94/n` `W_ang`: natZr's W_int 0.64 is carried over (n-zr); the walk passes from the
  written data start 0.32. 94Zr's W_ang is natZr's.
- `elm/Pb_206/n` `W_int`: W_int equals W_ang (1.28); the walk at I_int passes down to 0.64.
- `elm/Pb_206/n` `W_ang`: the 5.12–10.24 bin fails on one set's scatter (n-pb); kept at 1.28. The walk gives
  floor-10.24 with check 1.28-10.24.
- `elm/Sr_86/n` `W_int`: the check band runs down to today's limit 0.03 MeV; the walk's narrow edge is 0.04 (no
  populated bin below).
- `elm_light/O_0/n` `W_int`, `elm_light/O_16/n` `W_int`: the quarter-octave bins at 8.61–12.18 MeV are marginal;
  W_int is raised to W_ang (12.2), the marginal band a check band (n-o).
- `elm_light/C_0/p` `W_ang`, `elm_light/C_0/p` `W_int`, `elm_light/C_12/p` `W_ang`, `elm_light/C_12/p` `W_int`:
  elastic excitation-function data, not the light-proton default (p-c-o).
- `elm_light/O_0/p` `W_ang`, `elm_light/O_0/p` `W_int`, `elm_light/O_16/p` `W_ang`, `elm_light/O_16/p` `W_int`:
  the same (p-c-o).

### Quarter-octave edges

The quarter-octave edge differs from the table's edge. The table is on the quarter-octave edge for 12C and 16O W_ang
(the 10.24–12.18 bin fails clearly, the bins above pass); everywhere else it keeps the factor-2 edge:

- `elm_light/C_0/n` `W_ang`, `elm_light/C_12/n` `W_ang`: 12.2 on the quarter-octave edge; the factor-2 bin
  10.24–20.48 is borderline (n-c).
- `elm_light/O_0/n` `W_ang`, `elm_light/O_16/n` `W_ang`: 12.2 on the quarter-octave edge; the factor-2 bin
  10.24–20.48 fails (n-o).
- Quarter-octave edge above the table's: `elm_light/S_0/n` `W_ang`, `elm_light/S_32/n` `W_ang`,
  `elm_light/S_34/n` `W_ang` (6.09), `elm/Pb_0/n` `W_ang` (1.81).
- Quarter-octave edge below the table's, where the top quarter-octave bins of the failing factor-2 bin do not fail
  clearly: `elm/Ca_0/n` `W_int` (1.81), `elm/Ca_0/n` `W_ang`, `elm/Ca_40/n` `W_ang` (4.31), `elm/Ni_0/n`
  `W_ang`, `elm/Pb_208/n` `W_ang` (2.15), `elm/Sn_0/n` `W_ang`, `elm/Sn_116/n` `W_ang`, `elm/Sn_118/n` `W_ang`
  (0.034), `elm/Sn_120/n` `W_ang` (0.11), `elm/Sn_122/n` `W_ang` (0.27), `elm/Sr_86/n` `W_ang` (0.76),
  `elm/Zr_90/n` `W_ang` (0.91), `elm_light/Ar_0/n` `W_ang`, `elm_light/Ar_40/n` `W_ang` (3.62), `elm_light/Mg_0/n`
  `W_ang`, `elm_light/Mg_24/n` `W_ang`, `elm_light/Mg_26/n` `W_ang`, `elm_light/O_18/n` `W_ang`,
  `elm_light/Si_0/n` `W_ang`, `elm_light/Si_28/n` `W_ang` (7.24), `elm_light/S_0/n` `W_int`, `elm_light/S_32/n`
  `W_int`, `elm_light/S_34/n` `W_int` (3.04).

Quarter-octave edges are written rounded: 12.18 MeV as 12.2 (12C and 16O neutrons).
