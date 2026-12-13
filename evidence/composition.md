# Sample composition: the evidence

What sample each angle-integrated data set (neutron total and proton reaction cross sections) was measured on, where
EXFOR's coding alone does not settle it: isotope-coded samples that were natural, stated enrichments EXFOR's codes
miss, data the authors already corrected to the pure isotope, and compound samples. The method (record field
`composition`, the 90 % isotopic threshold, the 98 % rule, composition weights) is in
[docs/METHODS.md](../docs/METHODS.md#composition). The decisions are data in
[src/nn_corpora/decisions.py](../src/nn_corpora/decisions.py): `ISOTOPE_CODED`, `SIBLING_ASSAY`, `SILENT_CO`,
`COMPOSITION_OVERRIDES`, `COMPOSITION_NORM`, `AUTHOR_CORRECTED`, `AUTHOR_RENORMALISED`, `ENRICHMENT`, `SET_ASIDE`;
`integral_curate.composition` applies them.

Every isotope-coded record without a stated composition carries the flag
`isotope_coded_no_stated_composition: <action> (<source>)` and a link to this page. Actions:

| action | what the record becomes |
|---|---|
| natural | recoded as the natural element (its `X_0` file), natural composition weights |
| abundance | kept as the coded isotope (paper silent or unavailable, natural abundance >= 98 %), flagged |
| isotopic | the stated assay (weights; kind `isotopic` at >= 90 % of the coded isotope, else `enriched`) |
| author_corrected | the pure isotope: the authors corrected for the other isotopes (no weights) |
| unfolded | kept as the coded isotope: the authors unfolded it from natural and enriched samples |
| superseded | not used by default |
| exclude | composition `unknown`: kept, not used by default |

Quotes are short and verbatim; longer statements are paraphrased. "Inference" marks what the source does not state.
"Paper not obtained" means the decision rests on EXFOR's text alone.

The 98 % rule: if a sample kept as its coded isotope was natural after all, the bias is at most
(1 - a) max_i |sigma_i / sigma_A - 1|, a the isotope's natural abundance. Isotopes of one element differ in sigma_tot by
<~ 10 % (A^(2/3) scaling, low-energy structure aside), so a >= 0.98 bounds the bias by 0.2 %, below the smallest stated
normalisation in the corpus (0.5 %). It covers 12C (98.94 %), 16O (99.76 %), 232Th and depleted 238U; it does not
cover 40Ca (96.94 %), 20Ne (90.48 %) or 28Si (92.23 %), which need the paper.

## Natural samples coded as an isotope

### Natural by the paper

#### 11326002

12C sigma_tot. Huddleston et al., PR 117, 1055 (1960), p. 1055: the sample "consisted of a cylinder of pile-grade
graphite". Natural.

#### 12524007

12C sigma_tot. Coon et al., PR 88, 562 (1952), p. 563: "Whenever possible the samples were made of the pure element";
Table I lists carbon as graphite. EXFOR SAMPLE: graphite. Natural.

#### 12524009

16O sigma_tot. Coon et al., PR 88, 562 (1952), p. 563, Table I: oxygen as a gas sample, in cylinders 40 in. long.
Natural.

#### 12524059

16O sigma_tot. Coon et al., PR 88, 562 (1952), p. 563, Table I: oxygen as H2O. Natural.

#### 12640003

12C sigma_tot. Sleator, PR 72, 207 (1947), p. 211: graphite from the National Carbon Company. EXFOR SAMPLE: paraffin
and graphite layers. Natural.

#### 13850002

12C sigma_tot. Carpenter, PR 114, 510 (1959), p. 513: the elements were chosen for their availability in large
quantity at high purity (bulk elements). Natural.

#### 10047011

16O sigma_tot. Foster & Glasgow, PRC 3, 576 (1971), p. 581: oxygen from a B2O3 glass prepared by roasting chemically
pure boric acid. EXFOR SAMPLE: B2O3 glass. Natural.

#### 14170002

28Si sigma_tot (Mishra et al.). PRC 44, 2419 (1991), p. 2420: "The sample used was natural silicon"; the cross
section measured is a weighted average over the isotopes. Natural. The set is also set aside: a digitised curve
(EXFOR STATUS CURVE) at a median 0.78 of its 15 overlapping sets above 5 MeV.

#### C1862002

12C sigma_R. Slaus et al., PRC 12, 1093 (1975), p. 1093: "natural targets", except O gas and SiO2 for the oxygen
measurements. EXFOR SAMPLE: carbon 20.5 and 32.1 mg/cm2. Natural.

### Natural by the chemical form in EXFOR

The paper was not obtained for these; EXFOR's SAMPLE text names a natural chemical form (graphite, water, an oxide).
Inference: the isotopic composition is natural.

#### 20302008

12C. Nishimura et al., JAERI-M-6883 (1977). SAMPLE: reactor-grade graphite, 2.50 cm diameter.

#### 20909002

12C. Uttley & Diment, AERE-PR/NP-9 (1966). SAMPLE: reactor-grade graphite, about 0.3 atoms/b.

#### 21044002

12C. Manero et al., NP 59, 583 (1964). SAMPLE: cylinders of reactor-quality graphite, 5 and 7.5 cm long.

#### 21096002

12C. Diment & Uttley, EANDC(UK)-94AL (1968). SAMPLE: two reactor-grade graphite samples, 0.0842 and 0.2997 atoms/b;
"about 1.1 percent of C-13 in the graphite".

#### 21364004

12C. Allen & Ferguson, PPS A 68, 1077 (1955). SAMPLE: graphite, 9 in. long, 2 in. diameter, in brass cylinders.

#### 21864003

12C. Aizawa et al., JNST 20, 354 (1983). SAMPLE: reactor-grade graphite (total impurity 3 ppm), 1.674 g/cm3.

#### 22573004

12C. Didier, J. Phys. Rad. Suppl. 22, 149. EXFOR codes the reaction as 6-C-12(N,TOT) = 6-C-0(N,TOT).

#### 30113004

12C. Angeli et al., Acta Phys. Hung. 28, 87 (1970). SAMPLE: solid graphite, lengths for about 50 % transmission.

#### 30305002

12C. Mubarakmand et al., NIM 115, 345 (1974). SAMPLE: graphite cylinder, 1 in. diameter, 2 in. high.

#### 31457002

12C. Pham Zuy Hien et al., INDC(NDS)-265 (1992). SAMPLE: pellets or cylinders of nuclear-grade graphite, 18 mm diameter.

#### 31807002

12C. Artemov et al., Bull. Russ. Acad. Sci. Phys. 84, 894 (2020). SAMPLE: the element, 148 mm thick, 2.25 g/cm3
(graphite).

#### 11151005

16O. Measday & Palmieri, NP 85, 129 (1966). SAMPLE: water.

#### 21789003

16O. Alphonce et al., Phil. Mag. 46, 295 (1955). SAMPLE: light and heavy water in copper tubes, same number of O atoms.

#### 20907014

16O. Meier et al., Helv. Phys. Acta 42, 813 (1969). SAMPLE: copper vessels filled with H2O and D2O (and D2-18O).

#### O0579004

16O sigma_R. Ingemarsson et al., NPA 653, 341 (1999). SAMPLE: a 62.0 mg/cm2 SiO2 target.

### Carbon and oxygen samples with nothing stated

Neither EXFOR nor the paper (where obtained) states a composition. Carbon and oxygen samples with nothing said are
taken as natural (`SILENT_CO`). The 98 % rule would also have kept them as the coded isotope; at 98.9 % (C) and
99.8 % (O) the two readings differ by < 0.2 %.

#### 10037011

12C. Boschung et al., NPA 161, 593 (1971); paper not obtained. EXFOR: no SAMPLE.

#### 11288002

12C. Harlow et al., NP 67, 249 (1965); paper not obtained. EXFOR: nothing on the sample.

#### 11327002

12C. PR 121, 1150 (1961), p. 1150: disks 1 to 2 in. in diameter on a sample changer; no composition.

#### 20910004

12C. Langsford et al., Antwerp conference (1965), p. 529; paper not obtained. SAMPLE: a 1 cm thick C target.

#### 21103002

12C. Bowen et al., NP 22, 640 (1961); paper not obtained. SAMPLE: a cylindrical carbon rod checked for blow holes.

#### 21257002

12C. Guarrini et al., NSE 31, 341 (1968); paper not obtained. Common SAMPLE: all samples 99.9 % pure elements.

#### 21378003

12C. Taylor & Wood, Phil. Mag. 44, 95 (1953); paper not obtained. SAMPLE: "NO DETAILS".

#### 30764002

12C. Morales et al., NIM A 300, 312 (1991); paper not obtained. SAMPLE: C, 11.30e22 /cm2, 3.00 cm, purity 99.0 %.

#### 40482002

12C. Morozov et al., YFI-25, p. 41 (1977); paper not obtained. SAMPLE: thickness only.

#### 41382006

12C. Alexandrov et al., ISINN-5, p. 255 (1997); paper not obtained. EXFOR: nothing on the sample.

#### 30141003

16O. Angeli et al., Acta Phys. Hung. 30, 115 (1971); paper not obtained. EXFOR: nothing on the O sample.

#### 30410003

16O. Hsu et al., Chinese J. Phys. 1, 1 (1963); paper not obtained. EXFOR: O measured as a check of the main
measurement; nothing on the sample.

#### O0247008

12C sigma_R. Taylor & Wood, NP 25, 642 (1961); paper not obtained. SAMPLE: "Any Information is Absent".

#### O0247010

16O sigma_R. Taylor & Wood, NP 25, 642 (1961); paper not obtained. SAMPLE: "Any Information is Absent".

#### O0340003

12C sigma_R. Kirkby & Link, Can. J. Phys. 44, 1847 (1966); paper not obtained. SAMPLE: carbon, 320 mg/cm2; target
purity > 99 %.

#### O0368002

12C sigma_R. PR 140, B575 (1965), p. B581: foil targets a few thousandths of an inch thick; no composition. SAMPLE:
carbon target 23.72 +- 0.06 mg/cm2.

#### O0369002

12C sigma_R. Makino et al., NP 50, 145 (1964); paper not obtained. SAMPLE: "Any Information is Absent".

#### O1946002

12C sigma_R. Burge, NP 13, 511 (1959); paper not obtained. SAMPLE: "Carbon target was used" (the detector is also the
target).

#### O1947002

12C sigma_R. Cassels & Lawson, PPS A 67, 125 (1954); paper not obtained. SAMPLE: carbon, Al, Cu, Cd, Pb targets.

#### 22075221

12C sigma_tot. Takahashi et al. (OKTAVIAN, 1987), a single 14.1 MeV point; composition not stated. Natural.

#### O0741003

12C sigma_R. Wilkins & Igo, PR 129, 2198 (1963): carbon coded 12C, composition not stated. Natural.

#### O0475002

12C sigma_R (Meyer). Carbon coded 12C, composition not stated: natural. The set is also set aside (the entry's sigma_R
are about 30 % low for Sn and 12 % for Pb; C 0.20 b against 0.29–0.31 b of the other sets).

#### O0732002

12C sigma_R (Gooding). Carbon coded 12C, composition not stated: natural. The set is also set aside (the entry's
sigma_R(Sn) exceeds sigma_R(Pb), unphysical).

### Calcium

#### 10721002

40Ca sigma_tot. Johnson et al. (ORNL, 1973), conference report; paper not obtained. EXFOR states no composition; its
title is "Total Neutron Cross Section of Calcium". Inference: natural calcium. Recoded as natural Ca (the worst case
if it was enriched), with composition weights. The set also carries a set-specific low-energy systematic: it is
6–11 % above the Perey and Schwartz sets at 0.6–2.5 MeV, cause not identified (8 % shape term below 2.5 MeV).

## Kept as the coded isotope (natural abundance >= 98 %)

### 10047094

232Th sigma_tot. Foster & Glasgow, PRC 3, 576 (1971), p. 586: elements more than 99.0 % one isotope are labelled by
that isotope. Natural Th is 99.98 % 232Th (mononuclidic). Kept as 232Th.

### 13753030

238U sigma_tot. Abfalterer et al., PRC 63, 044608 (2001), p. 044608-1 and Table I: "the actinides Th and depleted U";
an 826.30 g depleted uranium sample, no assay. Depleted U is >= 99.27 % 238U. Kept as 238U.

## Unfolded by the authors

### 20261003

20Ne sigma_tot (Sikkema, Paris conference 1958, p. 541; paper not obtained). EXFOR SAMPLE: the 20Ne cross section is
derived from a natural-neon measurement (NP 3, 375) and a 98.1 % 22Ne-enriched sample. The unfolding uncertainty is
not stated. Kept as 20Ne, flagged.

## Stated assays

### 30201003

40Ca sigma_tot. Winterhalter, Z. Phys. 200, 487 (1967); paper not obtained. EXFOR 30201001 SAMPLE: "99.9 % Ca-40".
Weights: 40Ca 0.999.

### O0341003

40Ca sigma_R. Dicello & Igo, PRC 2, 488 (1970), p. 490: foils from the Nuclear Division of Oak Ridge National
Laboratory; EXFOR SAMPLE: four targets, 99.97 % 40Ca, O < 1 wt%. Weights: 40Ca 0.9997.

### 11794007

206Pb sigma_tot. Haas & Okhuysen, PR 132, 1211 (1963), p. 1212: the 206Pb was radiogenic lead, assay 204Pb 0.08 %,
206Pb 88.25 %, 207Pb 8.78 %, 208Pb 2.92 %; the total cross section is for the radiolead sample. EXFOR SAMPLE:
"RADIO-LEAD SAMPLE. 88.25 PERCENT PB-206".

### 11497030

206Pb sigma_tot. Carlson & Barschall, PR 158, 1142 (1967), p. 1143: two lead compositions were used, normal lead and
radiogenic lead with 88 % 206Pb (the remainder not itemised; a calibration fills it in natural proportions). EXFOR
REACTION free text: "RADIO-LEAD".

### 41517003

206Pb sigma_tot. Laptev, thesis (2004); ISINN-10, p. 79 (2003); not obtained. EXFOR SAMPLE: 110.2 g, 206Pb 91.2 %,
207Pb 6.0 %, 208Pb 2.8 %.

### 23123002

208Pb sigma_tot. Gritzay et al., ISINN-8, p. 165 (2000); not obtained. EXFOR SAMPLE: "98.3 % enrichment, 99.98 %
purity", metallic cylinder. Weights: 208Pb 0.983.

### 40075008

208Pb sigma_tot. Morozov et al., YFI-14, p. 8 (1972); not obtained. EXFOR SAMPLE: "Pb-208 98 % purity", hollow
cylinder. Weights: 208Pb 0.98.

### 41307003

208Pb sigma_tot. Morozov et al., Sov. J. Nucl. Phys. 21, 485 (1975); not obtained. EXFOR SAMPLE: "Pb-208 content is
98 %". Weights: 208Pb 0.98.

### 40935005

90Zr sigma_tot. Fedorov et al., VANT Ser. Yad. Konstanty 1985(1); not obtained. EXFOR SAMPLE: ZrO2, 90Zr 97.20 %,
91Zr 0.75, 92Zr 0.79, 94Zr 0.96, 96Zr 0.30 %.

### 40935007

92Zr sigma_tot. Fedorov et al. (as 40935005). EXFOR SAMPLE: ZrO2, 90Zr 4.46 %, 91Zr 1.47, 92Zr 92.00, 94Zr 1.82,
96Zr 0.25 %.

### 40935008

94Zr sigma_tot. Fedorov et al. (as 40935005). EXFOR SAMPLE: ZrO2, 90Zr 4.29 %, 91Zr 1.47, 92Zr 1.90, 94Zr 92.20,
96Zr 0.27 %.

### 41005

Sn isotopes sigma_tot (41005027–031: 116, 118, 120, 122, 124Sn). Musaelyan et al., Yad. Fiz. 50, 1531 (1989); not
obtained. The total-cross-section subentries state nothing. The elastic subentries of the same work, 41005032–036,
give the metal samples' enrichments: 97.8 % 116Sn, 98.5 % 118Sn, 99.6 % 120Sn, 95.7 % 122Sn, 97.2 % 124Sn
(`SIBLING_ASSAY`). Inference: the same metal samples were used for both. Weights from those assays, flagged "assay
from sibling subentry".

## Superseded

### 41382008

208Pb sigma_tot (Alexandrov et al., ISINN-5, 1997). EXFOR: superseded by 41517005, "new correction was" applied to the
same ORNL sample. Not used by default.

## Composition not established (unknown)

Kept in the corpus with composition `unknown`, not used by default.

### 20435005

64Ni sigma_tot. Spencer & Beer, KFK-1517 (1972). EXFOR 20435001: an "unbroadened cross section" calculated from
resonance parameters, not a measured average; the composition is not stated.

### 12524053

206Pb sigma_tot. Coon et al., PR 88, 562 (1952), p. 563, Table I: "Pb 206 Cast", lead of atomic weight 206
(radiogenic); no assay.

### 10277002

92Mo sigma_tot. Lambropoulos et al., NPA 201, 1 (1973); not obtained. EXFOR: thickness 0.1146 atoms/b, Mo oxide,
corrected for oxygen; no composition. (The ANL report ANL-NDM-7 may give it.)

### 10277006

94Mo sigma_tot. As 10277002; thickness 0.1214 atoms/b.

### 10524006

92Mo sigma_tot. Smith et al., NPA 244, 213 (1975); not obtained. EXFOR: "Data corrected for oxygen content of
samples"; no enrichment.

### 12191006

206Pb sigma_tot. Day & Levin, private communication (1965): nothing stated.

### 12191010

208Pb sigma_tot. Day & Levin, private communication (1965): nothing stated.

### 40302009

144Sm sigma_tot (a single 14.2 MeV point). Dyumin et al., Bull. Acad. Sci. USSR Phys. Ser. 37 (1973); not obtained.
EXFOR 001: oxides converted to fluorides; no enrichment stated.

### 40302010

148Sm sigma_tot (natural abundance 11.25 %). Dyumin et al. (as 40302009): same entry and SAMPLE text, no enrichment
stated.

### 14121002

116Sn sigma_tot. Koehler et al., Trieste conference; not obtained. EXFOR 001 SAMPLE: "Isotopically enriched samples";
the percentage is not stated.

### 14261003

86Sr sigma_tot. Harvey, private communication: the SAMPLE gives the thickness (2.034 b/atom) only.

### 11452

90Zr, 92Zr, 94Zr sigma_tot (11452011, 11452012, 11452013). Newson et al., Ann. Phys. 8, 211 (1959); not obtained.
EXFOR: nothing on the samples.

### 11876

90Zr, 92Zr, 94Zr, 96Zr sigma_tot (11876002, 11876006, 11876010, 11876016). Good & Kim, PR 165, 1329 (1968), p. 1330:
the samples were available only as oxides of the separated isotopes, about 30 and 50 b/atom (96Zr: limited quantity,
about 48 b/atom); the enrichment is not stated.

### 11370002

18O sigma_tot. Vaughn et al., BAPS 6, 374 (1961); not obtained. EXFOR: nothing.

### 11382002

18O sigma_tot. Salisbury et al., NP 64, 343 (1965); not obtained. EXFOR: nothing.

### 20907022

18O sigma_tot. Meier et al., Helv. Phys. Acta 42, 813 (1969). EXFOR 001 SAMPLE: copper vessels filled with D2-18O;
no assay.

## Corrected to the pure isotope by the authors

These records are the pure isotope, never composition-weighted, so the correction is not applied twice. The record
carries the quote and source in `composition.composition_corrected_by_authors` and the sample's assay, where known, in
`measured_sample_isotopes`. No paper states a separate uncertainty for the correction beyond what the records already
carry ([correction systematics](#correction-systematics)).

### 14661006

64Ni sigma_tot. Pruitt et al., PRC 102, 034601 (2020), p. 6: "the cross section for 64Ni was corrected for the
isotopic enrichment of our sample (92.2%) using our measured natNi cross section". Sample: 92.2 % 64Ni.

### 21171004

18O sigma_tot. Schellenberg et al., Helv. Phys. Acta 32, 357 (1959); not obtained. EXFOR 21171001: a gas mixture of
46.6 % 18O and 53.4 % 16O, "CORRECTED FOR OTHER" isotopes.

### 41517005

208Pb sigma_tot. Laptev, thesis (2004); not obtained. EXFOR SAMPLE: 231.6 g, 206Pb 1.08 %, 207Pb 1.79 %, 208Pb
97.2 %; "Correction for contribution" of the other Pb isotopes.

### C1217

Zr and Sn sigma_R (C1217014, 016, 017, 018, 020, 022). Dicello & Igo, PR 157, 1001 (1967), p. 1013: the tabulated
(sigma_R)corr is "the value of (sigma_R)av corrected for isotope impurities in the targets". EXFOR C1217001: "Data
corrected for samples impurities". The enrichment itself is not stated; read as isotopic (`ENRICHMENT`, >= 90 %).

### C0424

Sn sigma_R (C0424002, 004, 005, 006, 007, 008; samples 80–98 %). Carlson et al., Can. J. Phys. 73, 512 (1995); paper
not obtained. EXFOR C0424001 CORRECTION: "Corrected for ... isotopic impurities". EXFOR's DATA-ERR includes the
uncertainty of the corrections applied.

### 13569018

208Pb sigma_tot. Finlay et al., PRC 47, 237 (1993). EXFOR SAMPLE gives two samples: a radiogenic "R206" sample and an
"R208 + natural Pb" sample with matched 206Pb and 207Pb thicknesses (R206: 0.10592 and 0.01026 atoms/b; R208 + natural
Pb: 0.10612 and 0.01024) and 208Pb 0.00357 against 0.29552 atoms/b. The difference of the two transmissions is 208Pb
alone (0.292 atoms/b): a compensating-sample measurement. The paper, p. 240: the R206 sample was the proper
"sample-out" compensator "to obtain a true measure of sigma_T(208Pb)". Coded 208Pb; not natural Pb. Normalisation: the
stated < 0.5 % (+) 0.1 % for the compensator, which the paper (p. 238) says agreed with the enriched sample "to better
than three significant figures".

### 10896002

206Pb sigma_tot. Horen, Harvey & Hill (ORELA), PRC 20, 478 (1979), p. 479: the compensated measurement gives "an
effectively pure sample of 206Pb (i.e., >99.5%)". EXFOR METHOD: a composite sample corrects for 207Pb and 208Pb in the
206Pb sample, effective purity > 99.5 %; "Below energy of 70 keV, no compensation sample is used". The SAMPLE ENR codes
(88.38 % 206Pb and a 92.4 % 207Pb compensating sample) describe two samples, not one composition (they sum to 1.81).
Below 70 keV the sample is the 88.38 % cylinder: those points are not used by default.

### 13852008

206Pb sigma_tot. Hicks et al., PRC 49, 103 (1994). EXFOR 13852001 CORRECTION: "Corrected for contributions of other
isotopes in samples". Sample 88.6 % 206Pb, 8.5 % 207Pb, 2.9 % 208Pb. The paper describes the unfolding for the
scattering yields; that it covers sigma_tot is an inference.

### 10884005

12C sigma_tot. Auchampaugh et al. (1979). EXFOR CORRECTION: "Corrected for minor isotopic impurities in sample".
Sample 99.95 % 12C.

### 41348002

208Pb sigma_tot. Enik et al. (1995). EXFOR CORRECTION: "For known impurities (-(1-3)mb)". Sample 98.3 % 208Pb. The
correction is at most 0.06 % of sigma.

### 13569010

40Ca sigma_tot. Finlay et al., PRC 47, 237 (1993), p. 243: the mass numbers on the sample container were "clearly
erroneous", and the authors renormalised their transmission measurements upward by 2 % to two compatible Oak Ridge
Ca measurements below 80 MeV. This is a renormalisation, not an isotopic correction (`renormalised_by_authors`); the
record is the authors' 40Ca values with the 3 % normalisation stated for renormalised cases (p. 241). Inference: the
Oak Ridge references may be natural Ca, so this set's normalisation is tied to natural-Ca data.

## Compositions read by hand

### 10338003

natZr sigma_tot (Zircaloy-2). EXFOR SAMPLE: 98.20 % natural Zr, 1.30 % Sn, 0.13 % Fe, 0.09 % Cr, 0.05 % Ni (by mass).
The other elements are not subtracted. Kind `compound`, Zr natural.

### 10225015

natZr sigma_tot (Green, also 10225016 and 10225017). EXFOR SAMPLE: "Zircalloy sample", grade not stated. Typical
Zircaloy-2/4: about 98.2 % Zr, 1.2–1.7 % Sn, 0.1–0.2 % Fe, 0.1 % Cr, <= 0.05 % Ni by mass; the other elements are not
subtracted. Estimated bias <~ 0.3 % (inference: about 1.1 at.% Sn at sigma_Sn / sigma_Zr about 1.1–1.3, about 0.4 at.%
Fe, Cr, Ni at 0.5–0.7 sigma_Zr). Kind `compound`, Zr natural.

### 10225018

90Zr sigma_tot (Green; also 10225019, and 92Zr 10225020). EXFOR: "No correction for remaining 2% Zr isotopes"
(10225020: 5 %). Not corrected by the authors: the stated composition is used with weights.

### 40617008

94Zr sigma_tot (Pasechnik et al.). EXFOR SAMPLE text: 90Zr 4.29 %, 91Zr 1.34 %, 92Zr 1.90 %, 94Zr 92.2 %, 96Zr 0.27 %;
ZrO2, the oxygen subtracted by the authors (water-layer transmission). EXFOR's code (40-ZR-100,ENR=0.922) names
the wrong isotope (100Zr): an EXFOR coding error. Recoded to 94Zr at 92.2 % from the listing.

### 10468

90Zr and 92Zr sigma_tot (10468002, 10468005). P. Guenther, A. Smith, J. Whalen, PRC 12, 1797 (1975), p. 1797: the
samples were made from isotopically separated material enriched to more than 95 at.%, with the mass assay in Table I;
the cross sections are "barns per atom of the respective samples assuming 100% isotopic enrichment" (not corrected).
Table I (p. 1798), at.% of 90/91/92/94/96Zr: 90Zr sample 97.72, 1.07, 0.51, 0.56, 0.15; 92Zr sample 2.54, 1.04,
95.13, 1.11, 0.18.

### 10639005

120Sn sigma_tot. R. F. Carlton, S. Raman, J. A. Harvey, G. G. Slaughter, PRC 14, 1439 (1976), p. 1439:
"98.4% enriched samples of 120Sn"; p. 1440: "a highly enriched sample (98.4% 120Sn)". The other 1.6 % is not itemised.

### 12215003

208Pb sigma_tot. J. L. Fowler et al., PR 127, 2192 (1962), footnote 10, p. 2192: the ORNL Isotopes Division gave the
analysis 208Pb (99.75 +- 0.05) %, 207Pb 0.05 %, 206Pb 0.2 %.

### 13735002

208Pb sigma_tot (Carlton, ORELA; abstract in BAPS). Enrichment not stated. An ORNL isotope-program sample: assumed
>= 99 % 208Pb, flagged. A composition systematic of 0.1 % is added in quadrature to the normalisation: natPb / 208Pb of
the dense sets is 0.98–1.00 below 300 MeV, and natural Pb is 47.6 % other isotopes, so 1 % of other isotopes moves
sigma_tot by <= 0.07 %.

### 13732002

208Pb sigma_tot (Harvey, ORELA, private communication). As 13735002: assumed >= 99 % 208Pb, flagged, 0.1 % composition
systematic in the normalisation.

### 10817

118, 120, 122, 124Sn sigma_tot (10817002–005). Rapaport et al., NPA 341, 56 (1980), p. 57: the scattering samples,
loaned by the ORNL Isotope Division, were cylindrical and "had an enrichment greater than 90%"; the total cross
sections used the same samples (transmission). Lower bound 90 %: isotopic. Inference, not applied: they may be the ORNL
samples of Harper et al. (entry 12791), whose Table I gives full compositions.

### 13569012

90Zr sigma_tot. Finlay et al., PRC 47, 237 (1993): a "ZrO2 sample enriched in 90Zr", 0.1766 atoms/b; the enrichment is
not given. Assumed >= 80 % 90Zr, flagged. Normalisation: the authors' 3 % for renormalised cases (p. 241) (+) 4 %
(`COMPOSITION_NORM`) for the authors' -2.5 % renormalisation (taken whole as one standard deviation) and the unstated
enrichment: other Zr isotopes differ from 90Zr by <~ 4 % in sigma_tot above 5 MeV (A^(2/3)), <~ 1 % at >= 80 % 90Zr,
and the oxygen subtraction adds about 1–2 %; sqrt(2.5^2 + 2^2 + 1^2) is about 3.4 %, rounded up to 4 %. Total 5 %.

## Stated as not corrected

The composition weights apply to these: the authors say they did not correct for the other isotopes (or corrected
only for other elements).

### 13605002

124Sn sigma_tot (Carlton et al.). The paper (p. 2447): "The cross sections represented are per atom of tin in the
sample." Sample 73.47 % 124Sn.

### 11575017

206Pb sigma_tot (Macklin, 1964). Neutron total cross section for radiogenic lead (88 % 206Pb); the total is not
corrected (the capture data are).

### 10047

Foster & Glasgow, PRC 3, 576 (1971): the isotope cross sections are effective compositions of algebraic combinations
of samples (e.g. 10047091 206Pb, 10047092 208Pb, 10047102 40Ca), with the stated compositions used as weights.

### 12955004

48Ca sigma_tot (Harvey). Corrected for the oxygen and carbon in the sample only. Sample 96 % 48Ca.

### 12981002

40Ca sigma_tot (Camarda). EXFOR: "DATA WERE CORRECTED FOR BACKGROUND, FOR CARBON AND OXYGEN IN THE SAMPLES AND
DEAD-TIME". Sample 99.87 % 40Ca.

## Enrichment stated in the entry text

### O0081

sigma_R (Menet et al., PRC 4, 1114 (1971)). EXFOR O0081001: "All the targets were isotopically enriched to at least
90%". Lower bound 90 %: isotopic.

### O0743

sigma_R. EXFOR O0743001: "All Targets were Enriched To at Least 90%". Lower bound 90 %: isotopic.

## Compound samples left out or set aside

### 13587

144Sm sigma_tot (Macklin, 1993; 13587003, 007, 008, 009). Set aside. The thick Sm2O3 runs (008, 009; 0.00691 atoms/b)
lie 4.6–6.2 b above the thin run 007 at 20–190 keV (an additive excess; the ratio falls from 0.94 to 0.57), and the 16O
resonances at 0.434, about 1.0 and 1.31 MeV appear at full size (009: 27.0 b at 420–450 keV against about 11 b
around). Inference: the oxygen (1.5 O per Sm, about 1.5 sigma(16O), about 5.5 b) was not subtracted; a thickness or
units error would be multiplicative, and self-shielding acts the other way. 009 is also 13 b at 10–23 MeV against
5.1 b at 14.2 MeV (Dyumin). EXFOR gives 96.47 % 144Sm where the paper gives an effective 99.61 % with a natural Sm2O3
compensator. The thin capture disk 007 (0.00161 atoms/b) has per-point errors of about 100 % below 0.2 MeV, in resolved
resonances.

### 10377008

natSi sigma_tot (Perey et al., 1972). EXFOR codes 14-SI-OXI(N,TOT): an SiO2 sample filed as natural Si.
sigma / [sigma(Si) + 2 sigma(O)] = 1.009 over 6–28 MeV: the oxide's cross section, not silicon's. Excluded.

### O0325005

19F sigma_R. EXFOR tabulates the teflon molecule (CF2), not fluorine. Excluded; reported as an EXFOR coding error
([docs/EXFOR_ERRORS_FOR_NRDC.md](../docs/EXFOR_ERRORS_FOR_NRDC.md)).

## Natural samples in the ELM-light angular data

ELM-light files natural samples of C, O, Ne, Si, S and Ar (dominant isotope >= 90 %) under the dominant isotope and
drops natural Mg (79 % 24Mg) ([docs/METHODS.md](../docs/METHODS.md#composition)). Natural samples EXFOR codes as the
isotope are found from the SAMPLE text, e.g. Virdis (entry 21773), "SAMPLE (12-MG-24,NAT=0.79)".

### O2096002

Mg(p,p) at 9.63 MeV, coded 24Mg. Greenlees & Souch, PPS A 69, 686 (1956): measured on "a piece of pure Mg foil",
i.e. natural Mg (79 % 24Mg). The SAMPLE text names no natural abundance, so the text search does not catch it; it is
dropped by hand. EXFOR's figure digitisation is also about 300x below Rutherford at 7°.

## Correction systematics

What the papers and EXFOR say about the uncertainty of the authors' corrections, against what the record carries:

| subentry | statement | in the record | added |
|---|---|---|---|
| 13569010 | ERR-ANALYS "NORMALIZATION UNCERTAINTY IS <3%" (renormalised cases, p. 241) | 3 % normalisation | none |
| 13569018 | compensator "better than three significant figures" (p. 238): 0.1 % | 0.5 % (+) 0.1 % normalisation | none |
| C0424002–008 | DATA-ERR: statistics plus the uncertainty of the corrections applied | per-point DATA-ERR | none (would double count) |
| 13852008 | ERR-ANALYS "Total uncertainty <2%", not split | per-point error | none |
| 41517005 | "(ERR-SYS) Systematic error about 1 %", not split | ERR-SYS per point | none |
| 10884005 | ERR-SYS 1.7 % (thickness 0.7, background 1, normalisation 1, dead time 0.5); none for the isotopes | ERR-SYS | none |
| 41348002 | the correction is -(1–3) mb (<= 0.06 % of sigma), no uncertainty | none | none (negligible) |
| 14661006 | none stated (inference: 7.8 % x about 1 % natNi uncertainty, about 0.08 %) | 1 % entry normalisation | none |
| 21171004 | "SYSTEMATIC ERRORS ARE NEGLIGIBLE" | none | none |
| C1217*, 10896002 | none stated | none | none |
