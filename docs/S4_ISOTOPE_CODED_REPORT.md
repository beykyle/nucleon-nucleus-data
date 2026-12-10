# Stage-4 integral curation: Kyle's 12-10 (late) decisions A–K — report (2026-12-10)

Branch `s4-integral-curation`. Switches: `src/nn_corpora/elm_integral.py`, last section ("Kyle 12-10 (late) decisions
A-K"); summary table in `docs/S4_SELECTION.md`, last section. Papers were read from the local collection
`nucleon_nucleus_data/papers/` (git-ignored; 33 APS PDFs added there 12-10 with CATALOG rows). Quotes are short and
verbatim; *inference* marks what the source does not state. Agent work files (paper-check TSVs):
`build/s4/scripts_d/agent_tsv/` (git-ignored).

## A. Isotope-coded samples without a stated composition

**Rule change.** The "≥ natural abundance" rule (`composition()`: an isotope-coded sample with no composition read as at
least natural abundance, hence isotopic) is gone (`ISOTOPE_CODED_FLAG_RULE = True`). Every such record carries the
flag `isotope_coded_no_stated_composition: <action> (<source>)` and is decided per record in `ISOTOPE_CODED`.
Records not in that table become `unknown` (excluded).

**Proposed threshold: 98 %** (`ISOTOPE_CODED_KEEP_ABUNDANCE`). When the paper is silent or unavailable, a coded isotope
whose natural abundance is ≥ 98 % is kept as that isotope, flagged. Justification: if the sample was natural after all,
the bias is at most (1 − a)·max|σ_i/σ_A − 1|. Isotopes of one element differ in σ_tot by ≲ 10 % (A^{2/3} scaling;
low-energy structure aside), so a ≥ 0.98 bounds the bias by 0.2 %, below the smallest stated normalisation in the corpus
(0.5 %). It keeps 12C (98.94 %), 16O (99.76 %), 232Th (mononuclidic), depleted 238U; it does not keep 40Ca (96.94 %),
20Ne (90.48 %) or 28Si (92.23 %), which need the paper. A stricter 99 % would also drop the 19 silent carbon records
(all single points or short old sets, none in the 12C evaluation set except Bowen 21103002).

**Actions** (88 records: 86 in `ISOTOPE_CODED`, plus 13569010 (B) and 13569012; one row per record below):
- natural (paper or EXFOR chemical form: graphite, water, O2 gas, B2O3, SiO2): 24 → recoded to the natural element
  (X_0 file, composition weights). *Inference* where only the chemical form is given (reactor-grade graphite, water).
- abundance ≥ 98 %, paper silent/unavailable: 21 (19 C/O, natural Th 10047094, depleted U 13753030) → coded isotope, flagged.
- stated assay found in EXFOR text the parser missed, or in the paper: 11 (30201003 99.9 % 40Ca; O0341003 99.97 % 40Ca;
  Haas 11794007, Carlson 11497030, Laptev 41517003 radiogenic 206Pb; Gritzay/Morozov 208Pb 98–98.3 %; Fedorov 40935 Zr
  full assays) → weights.
- authors corrected to the pure isotope: 41517005 (Laptev 208Pb), 21171004 (Schellenberg 18O, 46.6 % gas) → pure isotope (B).
- unfolded by the authors: 20261003 (20Ne from natural Ne and a 98.1 % 22Ne sample) → kept as 20Ne, flagged.
- superseded: 41382008 (by 41517005) → set aside.
- exclude (composition not established): 26, incl. Johnson 10721002 (40Ca, title "calcium", *inference* natural; below
  98 %; proposal for Kyle: recode as natural Ca), Spencer 20435005 (64Ni: EXFOR says calculated from resonance
  parameters), Coon 12524053 (cast "Pb 206", no assay), Lambropoulos / Smith Mo, Day Pb, Newson / Good / Musaelyan
  Zr and Sn isotopes, Koehler 14121002, Harvey 14261003 (86Sr), Dyumin 40302009 (144Sm), 18O sets 11370002, 11382002,
  20907022.
- Finlay 13569012 (Zr, % not stated): stays hold-out shape-only (review C).

**Elsevier / other papers not obtainable** (DOI links for Kyle): Boschung NPA 161, 593 https://doi.org/10.1016/0375-9474(71)90388-5;
Harlow NP 67, 249 https://doi.org/10.1016/0029-5582(65)90126-4; Manero NP 59, 583 https://doi.org/10.1016/0029-5582(64)90035-5;
Bowen NP 22, 640 https://doi.org/10.1016/0029-5582(61)90474-6; Measday NP 85, 129 https://doi.org/10.1016/0029-5582(66)90136-2;
Taylor NP 25, 642 https://doi.org/10.1016/0029-5582(61)90189-4; Makino NP 50, 145 https://doi.org/10.1016/0029-5582(64)90198-1;
Burge NP 13, 511 https://doi.org/10.1016/0029-5582(59)90332-3; Ingemarsson NPA 653, 341 https://doi.org/10.1016/s0375-9474(99)00236-5;
Mubarakmand NIM 115, 345 https://doi.org/10.1016/0029-554x(74)90230-4; Morales NIM A 300, 312 https://doi.org/10.1016/0168-9002(91)90442-s;
Angeli NPA 119, 525 https://doi.org/10.1016/0375-9474(68)90255-8; Sikkema NP 3, 375 https://doi.org/10.1016/0029-5582(57)90033-0;
Lambropoulos NPA 201, 1 https://doi.org/10.1016/0375-9474(73)90684-2; Smith NPA 244, 213 https://doi.org/10.1016/0375-9474(75)90057-3
(ANL-NDM-7 on OSTI https://doi.org/10.2172/7350458 probably gives the Mo assay); Newson Ann. Phys. 8, 211
https://doi.org/10.1016/0003-4916(59)90019-3; Salisbury NP 64, 343 https://doi.org/10.1016/0029-5582(65)90362-7;
Dukarevich NPA 92, 433 https://doi.org/10.1016/0375-9474(67)90228-x; Bommer NPA 263, 86 https://doi.org/10.1016/0375-9474(76)90185-8;
Shane NIM A 614, 468 https://doi.org/10.1016/j.nima.2010.01.005; Carlson NPA 445, 57 https://doi.org/10.1016/0375-9474(85)90360-4;
Davison NPA 290, 45 https://doi.org/10.1016/0375-9474(77)90663-7; Malan Ann. Phys. 89, 284 https://doi.org/10.1016/0003-4916(75)90184-0.
Not Elsevier, not obtained: Carlson Can. J. Phys. 73, 512 (https://doi.org/10.1139/p95-074), Winterhalter Z. Phys. 200, 487
(https://doi.org/10.1007/bf01326239), Helv. Phys. Acta (Meier, Schellenberg), Phil. Mag., Proc. Phys. Soc., NSE, reports,
theses, Soviet journals.

Using database version x4i3_X4-2023-12-31 located in: /mnt/research/reactiontheoryinitiative/beyerkyl_local/x4db/unpack_exfor-2025/X4-2025-12-31
| entry | target | EXFOR says | paper (page): quote | nat. abund. of coded isotope | action |
|---|---|---|---|---|---|
| 10037011 | C-12 | nothing (no SAMPLE; METHOD TOF scattering expt) | not available: Boschung+, Nucl. Phys. A161, 593 (1971); https://doi.o… | 98.94 % | keep as coded isotope, flagged |
| 11288002 | C-12 | nothing | not available: Harlow+, Nucl. Phys. 67, 249 (1965); https://doi.org/1… | 98.94 % | keep as coded isotope, flagged |
| 11326002 | C-12 | nothing | 11326_PR117_1055.pdf (p. 1055): It consisted of a cylinder of pile-grade graphite 1.5 in. in diameter and 0.9 in. thick. | 98.94 % | recode natural (X_nat, weights) |
| 11327002 | C-12 | nothing on C sample (METHOD TOF) | 11327_PR121_1150.pdf (p. 1150): The samples, in the form of disks 1 to 2 inches diameter, were mounted on a sample changer | 98.94 % | keep as coded isotope, flagged |
| 12524007 | C-12 | SAMPLE Graphite | 12524_PR88_562.pdf (p. 563): Whenever possible the samples were made of the pure element. (Table I row: C, A=12, Sampl… | 98.94 % | recode natural (X_nat, weights) |
| 12640003 | C-12 | SAMPLE paraffin and graphite layers | 12640_PR72_207.pdf (p. 211): The graphite used for the carbon scatterers was obtained from the National Carbon Company… | 98.94 % | recode natural (X_nat, weights) |
| 13850002 | C-12 | nothing | 13850_PR114_510.pdf (p. 513): The elements used in this study were all chosen for their availability in large quantity … | 98.94 % | recode natural (X_nat, weights) |
| 20302008 | C-12 | SAMPLE 9.984 atoms/b, 2.50 cm diam, reactor grade | not available: Nishimura+, JAERI-M-6883 (1977) (report) | 98.94 % | recode natural (X_nat, weights) |
| 20909002 | C-12 | SAMPLE Reactor grade graphite, thickness about 0.3 atom/b | not available: Uttley+Diment, priv. comm. 1964; AERE-PR/NP-9 (1966); … | 98.94 % | recode natural (X_nat, weights) |
| 20910004 | C-12 | SAMPLE 1 cm thick C target | not available: Langsford+, Antwerp conf. 1965 p.529; EANDC-50-S; AERE… | 98.94 % | keep as coded isotope, flagged |
| 21044002 | C-12 | SAMPLE cylinders of reactor quality graphite, 5 and 7.5 cm long, 2.5 … | not available: Manero+, Nucl. Phys. 59, 583 (1964); https://doi.org/1… | 98.94 % | recode natural (X_nat, weights) |
| 21096002 | C-12 | SAMPLE two samples of reactor grade graphite, 0.0842 and 0.2997 atoms… | not available: Diment+Uttley, EANDC(UK)-94AL (1968); Helsinki conf. 1… | 98.94 % | recode natural (X_nat, weights) |
| 21103002 | C-12 | SAMPLE cylindrical carbon rod checked for blow holes; length and dens… | not available: Bowen+, Nucl. Phys. 22, 640 (1961); https://doi.org/10… | 98.94 % | keep as coded isotope, flagged |
| 21257002 | C-12 | 001 SAMPLE: all samples 99.9% pure elements (Na,K,Ca); C measured as … | not available: Guarrini+, Nucl. Sci. Eng. 31, 341 (1968); https://doi… | 98.94 % | keep as coded isotope, flagged |
| 21364004 | C-12 | SAMPLE graphite 9 in. long, 2 in. diam in brass cylinders; 0.2% H2 in… | not available: Allen+Ferguson, Proc. Phys. Soc. A68, 1077 (1955); htt… | 98.94 % | recode natural (X_nat, weights) |
| 21378003 | C-12 | SAMPLE "NO DETAILS" | not available: Taylor+Wood, Phil. Mag. 44, 95 (1953); https://doi.org… | 98.94 % | keep as coded isotope, flagged |
| 21864003 | C-12 | SAMPLE reactor grade graphite (total impurity 3 ppm), density 1.674 g… | not available: Aizawa+, J. Nucl. Sci. Technol. 20, 354 (1983); https:… | 98.94 % | recode natural (X_nat, weights) |
| 22573004 | C-12 | nothing on sample; REACTION coded (6-C-12(N,TOT))=(6-C-0(N,TOT)); TIT… | not available: Didier, J. Phys. Rad. Suppl. A (Phys. Appl.) 22, 149 (… | 98.94 % | recode natural (X_nat, weights) |
| 30113004 | C-12 | SAMPLE solid graphite; lengths for ~50% transmission | not available: Angeli+, Acta Phys. Hung. 28, 87 (1970) https://doi.or… | 98.94 % | recode natural (X_nat, weights) |
| 30305002 | C-12 | SAMPLE 1 inch diam, 2 inch high cylinder of graphite | not available: Mubarakmand+, Nucl. Instrum. Methods 115, 345 (1974); … | 98.94 % | recode natural (X_nat, weights) |
| 30764002 | C-12 | SAMPLE table: C, 11.30e22/cm2, 3.00 cm, purity 99.0% | not available: Morales+, Nucl. Instrum. Methods A300, 312 (1991); htt… | 98.94 % | keep as coded isotope, flagged |
| 31457002 | C-12 | SAMPLE pellets or cylinders, 18 mm diam, of nuclear grade graphite | not available: Pham Zuy Hien+, INDC(NDS)-265 (1992); INDC(VN)-007 (re… | 98.94 % | recode natural (X_nat, weights) |
| 31807002 | C-12 | SAMPLE chemical form element; 148 mm thick, 2.25 g/cm3 | not available: Artemov+, Bull. Russ. Acad. Sci. Phys. 84, 894 (2020);… | 98.94 % | recode natural (X_nat, weights) |
| 40482002 | C-12 | SAMPLE "See MISC for sample thickness" only | not available: Morozov+, YFI-25 p.41 (1977); Kiev conf. 1977 vol.4 p.… | 98.94 % | keep as coded isotope, flagged |
| 41382006 | C-12 | nothing | not available: Alexandrov+, ISINN-5 p.255 (1997), JINR-E3-97-213; ISI… | 98.94 % | keep as coded isotope, flagged |
| C1862002 | C-12 | SAMPLE carbon 20.5 and 32.1 mg/cm2 | C1862_PRC12_1093.pdf (p. 1093): natural targets, except for O gas and SiO2 used for O measurements. | 98.94 % | recode natural (X_nat, weights) |
| O0247008 | C-12 | SAMPLE "Any Information is Absent" | not available: Taylor+Wood, Nucl. Phys. 25, 642 (1961); https://doi.o… | 98.94 % | keep as coded isotope, flagged |
| O0340003 | C-12 | SAMPLE carbon, 320 mg/cm2; 001: target purity >99% | not available: Kirkby+Link, Can. J. Phys. 44, 1847 (1966); https://do… | 98.94 % | keep as coded isotope, flagged |
| O0368002 | C-12 | SAMPLE carbon target 23.72+-0.06 mg/cm2; 001: foil targets, thickness… | O0368_PR140_B575.pdf (p. B581): Foil targets of a few thousandths of an inch thickness were selected to give energy losse… | 98.94 % | keep as coded isotope, flagged |
| O0369002 | C-12 | SAMPLE "Any Information is Absent" | not available: Makino+, Nucl. Phys. 50, 145 (1964); https://doi.org/1… | 98.94 % | keep as coded isotope, flagged |
| O1946002 | C-12 | SAMPLE "Carbon target was used"; COMMENT detector is also the target | not available: Burge, Nucl. Phys. 13, 511 (1959); https://doi.org/10.… | 98.94 % | keep as coded isotope, flagged |
| O1947002 | C-12 | SAMPLE carbon, Al, Cu, Cd, Pb targets | not available: Cassels+Lawson, Proc. Phys. Soc. A67, 125 (1954); http… | 98.94 % | keep as coded isotope, flagged |
| 10721002 | Ca-40 | no composition; title 'Total Neutron Cross Section of Calcium'; SAMPL… | not available: C.H.Johnson et al., Conf. Neutron Phys. & Nucl. Data, … | 96.94 % | exclude (unknown) |
| 13569010 | Ca-40 | EXFOR subentry SAMPLE: '54-GRAM SAMPLE OF ENRICHED 40CA', 0.1299 atom… | 13569_PRC47_237.pdf (p. 237; 243; 240 (Ta…): p237: 'three isotopically enriched samples of Ca, Zr, and'; p243: 'the mass numbers writt… | 96.94 % | pure isotope (authors corrected) |
| 30201003 | Ca-40 | EXFOR 001 SAMPLE: '99.9 % Ca-40' (input row missed this) | not available: D.Winterhalter, Z. Phys. 200, 487 (1967) (Springer, no… | 96.94 % | use stated assay (weights) |
| O0341003 | Ca-40 | SAMPLE: four targets, 99.97% Ca-40, O <1 wt%, 10.0/10.3/12.2/14.1 mg/… | O0341_PRC2_488.pdf (p. 490; 491): p490: 'The targets were made from foils obtained from the Nuclear Division, Oak Ridge Nat… | 96.94 % | use stated assay (weights) |
| 10277002 | Mo-92 | SAMPLE: thickness 1.146e23 atoms/cm2 (=0.1146 atoms/b); CORRECTION 'C… | not available (Elsevier): P.Lambropoulos et al., Nucl. Phys. A 201, 1… | 14.65 % | exclude (unknown) |
| 10524006 | Mo-92 | no enrichment; 'Data corrected for oxygen content of samples' | not available (Elsevier): A.B.Smith et al., Nucl. Phys. A 244, 213 (1… | 14.65 % | exclude (unknown) |
| 10277006 | Mo-94 | SAMPLE: thickness 1.214e23 atoms/cm2 (=0.1214 atoms/b); corrected for… | not available (Elsevier): P.Lambropoulos et al., Nucl. Phys. A 201, 1… | 9.19 % | exclude (unknown) |
| 20261003 | Ne-20 | SAMPLE: XS derived from natural neon measurement (NP 3,375) and Ne-22… | not available: Sikkema, Paris conf. 1958 p.541; underlying: Nucl. Phy… | 90.48 % | keep (unfolded by authors), flagged |
| 20435005 | Ni-64 | 001 ANALYSIS: exp. cross sections 'given per sample atom (incl. ... i… | not available: R.R.Spencer, H.Beer, KFK-1517 / EANDC(E)-146 (1972) (r… | 0.93 % | exclude (unknown) |
| 10047011 | O-16 | SAMPLE B(2)O(3) glass sample | 10047_PRC3_576.pdf (p. 581): the B2O3 glass which we prepared by roasting chemically pure boric acid (OCR "B,O,") | 99.76 % | recode natural (X_nat, weights) |
| 11151005 | O-16 | SAMPLE Water | not available: Measday+Palmieri, Nucl. Phys. 85, 129 (1966); https://… | 99.76 % | recode natural (X_nat, weights) |
| 12524009 | O-16 | SAMPLE Gas | 12524_PR88_562.pdf (p. 563): Table I row: "O 16 Gas 1.59+-0.03"; "Gas samples were contained in cylinders 40 in. long" | 99.76 % | recode natural (X_nat, weights) |
| 12524059 | O-16 | SAMPLE H2O | 12524_PR88_562.pdf (p. 563): Table I row: "O 16 H2O 1.56+-0.04" | 99.76 % | recode natural (X_nat, weights) |
| 20907014 | O-16 | SAMPLE copper vessels filled with H2-O16, D2-O16, D2-O18; ANALYSIS va… | not available: Meier+, Helv. Phys. Acta 42, 813 (1969); HPA 42, 597; … | 99.76 % | recode natural (X_nat, weights) |
| 21789003 | O-16 | SAMPLE light and heavy water in Cu tubes, same number of O atoms; hea… | not available: Alphonce+, Phil. Mag. 46, 295 (1955); https://doi.org/… | 99.76 % | recode natural (X_nat, weights) |
| 30141003 | O-16 | nothing on O sample (001: ~2 cm diam, ~50% transmission) | not available: Angeli+, Acta Phys. Hung. 30, 115 (1971); https://doi.… | 99.76 % | keep as coded isotope, flagged |
| 30410003 | O-16 | nothing on O sample; COMMENT: O measured as a check of the As measure… | not available: Hsu+, Chinese J. Phys. (Taiwan) 1, 1 (1963) | 99.76 % | keep as coded isotope, flagged |
| O0247010 | O-16 | SAMPLE "Any Information is Absent" | not available: Taylor+Wood, Nucl. Phys. 25, 642 (1961); https://doi.o… | 99.76 % | keep as coded isotope, flagged |
| O0579004 | O-16 | SAMPLE 62.0 mg/cm2 SiO2 target | not available: Ingemarsson+, Nucl. Phys. A653, 341 (1999); https://do… | 99.76 % | recode natural (X_nat, weights) |
| 11370002 | O-18 | nothing | not available: F.J.Vaughn et al., Bull. Am. Phys. Soc. 6, 374 (1961) … | 0.20 % | exclude (unknown) |
| 11382002 | O-18 | nothing | not available (Elsevier): S.R.Salisbury et al., Nucl. Phys. 64, 343 (… | 0.20 % | exclude (unknown) |
| 20907022 | O-18 | 001 SAMPLE: copper vessels filled with D2-O18; ANALYSIS: 'VALUE FROM … | not available: D.Meier et al., Helv. Phys. Acta 42, 813 (1969) (not A… | 0.20 % | exclude (unknown) |
| 21171004 | O-18 | SAMPLE: gas mixture 46.6% O-18, 53.4% O-16, 13 g O-18 in steel cylind… | not available: L.Schellenberg et al., Helv. Phys. Acta 32, 357 (1959)… | 0.20 % | pure isotope (authors corrected) |
| 11497030 | Pb-206 | REACTION free text 'RADIO-LEAD.' only; no assay | 11497_PR158_1142.pdf (p. 1143): 'For Pb two isotopic compositions were used, normal lead and radiogenic lead, which conta… | 24.10 % | use stated assay (weights) |
| 11794007 | Pb-206 | SAMPLE: 'RADIO-LEAD SAMPLE. 88.25 PERCENT PB-206' (input row missed t… | 11794_PR132_1211.pdf (p. 1212): 'the isotope Pb[206] used was in the form of radiogenic lead ... Pb[204] 0.08% Pb[206] 88… | 24.10 % | use stated assay (weights) |
| 12191006 | Pb-206 | nothing | not available: R.B.Day, J.S.Levin, private communication (1965); WASH… | 24.10 % | exclude (unknown) |
| 12524053 | Pb-206 | SAMPLE: 'Cast' only | 12524_PR88_562.pdf (p. 563 (Table I)): Table I row: 'Pb 206 Cast 5.40+-0.11'; text: 'Whenever possible the samples were made of … | 24.10 % | exclude (unknown) |
| 41517003 | Pb-206 | SAMPLE: 110.2 g, Pb-206 91.2%, Pb-207 6.0%, Pb-208 2.8% (input row mi… | not available: A.B.Laptev thesis (2004); ISINN-10 p.79 (2003) / JINR-… | 24.10 % | use stated assay (weights) |
| 12191010 | Pb-208 | nothing | not available: R.B.Day, J.S.Levin, private communication (1965); WASH… | 52.40 % | exclude (unknown) |
| 23123002 | Pb-208 | SAMPLE: '98.3 % enrichment, 99.98 % purity', metallic cylinder 20.8 m… | not available: O.O.Gritzay et al., ISINN-8 p.165 (2000) / JINR-E3-200… | 52.40 % | use stated assay (weights) |
| 40075008 | Pb-208 | SAMPLE: 'Pb-208 98 % purity' hollow cylinder 28 mm (input row missed … | not available: V.M.Morozov et al., YFI-14 p.8 (1972); Yad. Fiz. 17, 7… | 52.40 % | use stated assay (weights) |
| 41307003 | Pb-208 | SAMPLE: 'Pb-208 content is 98 %', transmission ~0.6 (input row missed… | not available: V.M.Morozov et al., Sov. J. Nucl. Phys. 21, 485 (1975)… | 52.40 % | use stated assay (weights) |
| 41382008 | Pb-208 | nothing in subentry; SPSDD by 41517005 ('new correction was applied') | not available: Yu.A.Alexandrov et al., ISINN-5 p.255 (1997) / JINR-E3… | 52.40 % | set aside (superseded) |
| 41517005 | Pb-208 | SAMPLE: 231.6 g, Pb-206 1.08%, Pb-207 1.79%, Pb-208 97.2%; CORRECTION… | not available: A.B.Laptev thesis (2004); ISINN-10 p.79 (2003) / JINR-… | 52.40 % | pure isotope (authors corrected) |
| 14170002 | Si-28 | SAMPLE Si cylinder 8.9 cm long; METHOD "attenuation by the 28Si sampl… | 14170_PRC44_2419.pdf (p. 2420): The sample used was natural silicon. Thus the cross section measured is a weighted averag… | 92.25 % | recode natural (X_nat, weights) |
| 40302009 | Sm-144 | 001: oxides converted to fluorides; no enrichment | not available: A.N.Dyumin et al., Bull. Acad. Sci. USSR Phys. Ser. 37… | 3.08 % | exclude (unknown) |
| 14121002 | Sn-116 | 001 SAMPLE: 'Isotopically enriched samples' | not available: P.E.Koehler et al., Conf. Nucl. Data Sci. Techn., Trie… | 14.54 % | exclude (unknown) |
| 41005027 | Sn-116 | nothing in total subentry; elastic subentry 41005032 of same work: me… | not available: R.M.Musaelyan et al., Yad. Fiz. 50, 1531 (1989) = Sov.… | 14.54 % | exclude (unknown) |
| 41005028 | Sn-118 | nothing in total subentry; elastic sibling 41005033: metal 98.5% Sn-1… | not available: R.M.Musaelyan et al., Yad. Fiz. 50, 1531 (1989) = Sov.… | 24.22 % | exclude (unknown) |
| 41005029 | Sn-120 | nothing in total subentry; elastic sibling 41005034: metal 99.6% Sn-1… | not available: R.M.Musaelyan et al., Yad. Fiz. 50, 1531 (1989) = Sov.… | 32.58 % | exclude (unknown) |
| 41005030 | Sn-122 | nothing in total subentry; elastic sibling 41005035: metal 95.7% Sn-1… | not available: R.M.Musaelyan et al., Yad. Fiz. 50, 1531 (1989) = Sov.… | 4.63 % | exclude (unknown) |
| 41005031 | Sn-124 | nothing in total subentry; elastic sibling 41005036: metal 97.2% Sn-1… | not available: R.M.Musaelyan et al., Yad. Fiz. 50, 1531 (1989) = Sov.… | 5.79 % | exclude (unknown) |
| 14261003 | Sr-86 | SAMPLE: 'Thickness: 2.034 b/atom' only | not available: J.A.Harvey, private communication (Harvey CD, File 2, … | 9.86 % | exclude (unknown) |
| 10047094 | Th-232 | nothing | 10047_PRC3_576.pdf (p. 586): 'Arbitrarily, we have labeled elements which are more than 99.0% monoisotopic with the ma… | 99.98 % | keep as coded isotope, flagged |
| 13753030 | U-238 | SAMPLE: '826.30-g depleted uranium sample', 2.080 b/atom (input row m… | 13753_PRC63_044608.pdf (p. 044608-1; 044608-…): p1: 'the actinides Th and depleted U'; Table I: '238U 826.30 10.02 2.520 18.96 238.05 2.0… | 99.27 % | keep as coded isotope, flagged |
| 11452011 | Zr-90 | nothing | not available (Elsevier): H.W.Newson et al., Ann. Phys. (N.Y.) 8, 211… | 51.45 % | exclude (unknown) |
| 11876002 | Zr-90 | SAMPLE: each nuclide as oxide cylinders, ~30 and 50 b/atom; no enrich… | 11876_PR165_1329.pdf (p. 1330): 'Samples for this experiment were available only in the form of oxides ... Each nuclide w… | 51.45 % | exclude (unknown) |
| 13569012 | Zr-90 | SAMPLE: 'ZRO2 SAMPLE ENRICHED IN 90ZR', 0.1766 atoms/b; renormalized … | 13569_PRC47_237.pdf (p. 237; 240 (Table I…): p237: 'three isotopically enriched samples of Ca, Zr, and'; p243: 'renormalized our resul… | 51.45 % | unknown %: hold-out shape-only (review C), not training |
| 40935005 | Zr-90 | SAMPLE: ZrO2, Zr-90 97.20, Zr-91 0.75, Zr-92 0.79, Zr-94 0.96, Zr-96 … | not available: M.B.Fedorov et al., VANT Ser. Yad. Konstanty 1985(1), … | 51.45 % | use stated assay (weights) |
| 11452012 | Zr-92 | nothing | not available (Elsevier): H.W.Newson et al., Ann. Phys. (N.Y.) 8, 211… | 17.15 % | exclude (unknown) |
| 11876006 | Zr-92 | same as 11876002 | 11876_PR165_1329.pdf (p. 1330): 'Samples for this experiment were available only in the form of oxides ... Each nuclide w… | 17.15 % | exclude (unknown) |
| 40935007 | Zr-92 | SAMPLE: ZrO2, Zr-90 4.46, Zr-91 1.47, Zr-92 92.00, Zr-94 1.82, Zr-96 … | not available: M.B.Fedorov et al., VANT Ser. Yad. Konstanty 1985(1), … | 17.15 % | use stated assay (weights) |
| 11452013 | Zr-94 | nothing | not available (Elsevier): H.W.Newson et al., Ann. Phys. (N.Y.) 8, 211… | 17.38 % | exclude (unknown) |
| 11876010 | Zr-94 | same as 11876002 | 11876_PR165_1329.pdf (p. 1330): 'Samples for this experiment were available only in the form of oxides ... Each nuclide w… | 17.38 % | exclude (unknown) |
| 40935008 | Zr-94 | SAMPLE: ZrO2, Zr-90 4.29, Zr-91 1.47, Zr-92 1.90, Zr-94 92.20, Zr-96 … | not available: M.B.Fedorov et al., VANT Ser. Yad. Konstanty 1985(1), … | 17.38 % | use stated assay (weights) |
| 11876016 | Zr-96 | SAMPLE: mass 96 limited quantity, ~48 b/atom, 12 mm diam, oxide | 11876_PR165_1329.pdf (p. 1330): 'The isotope of mass 96 was available only in limited quantity ... corresponding to about… | 2.80 % | exclude (unknown) |

## B. No double correction (audit of every enriched / composition-weighted record)

`AUTHOR_CORRECTED` (subentry → quote, source, stated systematic, measured assay): those records are the pure isotope
(`composition.isotopes = [[A, Z, 1.0]]`), never weighted; `composition.composition_corrected_by_authors` holds the
quote and source on every record (null when not corrected); the measured assay is kept as `measured_sample_isotopes`.

Corrected by the authors (weights would have double-corrected where the curated weights were < 1):
- Pruitt 14661006 (64Ni): "the cross section for 64Ni was corrected for the isotopic enrichment of our sample (92.2%)
  using our measured natNi cross section" (PRC 102, 034601, p. 6). Was weighted 0.922 → now pure.
- Finlay 13569010 (40Ca): labels "clearly erroneous ... We renormalized our transmission measurements upward by 2% to
  two compatible Ca measurements below 80 MeV from Oak Ridge" (PRC 47, 237, p. 243); EXFOR: "renormalizing upward by 2%
  to two ORNL measurements of Perey (1972) and Larson (1980)". Pure 40Ca, 3 % normalisation (EXFOR ERR-ANALYS "<3%").
  *Inference:* the ORNL references may be natural Ca, so its normalisation is tied to natural-Ca data.
- Finlay 13569018 (208Pb): compensator "to obtain a true measure of σT(208Pb)" (p. 240); already pure.
- Horen 10896002 (206Pb): "an effectively pure sample of 206Pb (i.e., >99.5%)" (PRC 20, 478, p. 479), above 70 keV only;
  below 70 keV not used (existing point range).
- Dicello C1217014–022 (Zr, Sn σ_R): "(σR)corr ... corrected for isotope impurities in the targets" (PR 157, 1001, p. 1013).
- Carlson 1995 C0424002–008 (Sn σ_R, 80–98 %): EXFOR CORRECTION "Corrected for ... isotopic impurities" (paper not
  obtained). Were weighted → now pure.
- Hicks 13852008 (206Pb, 88.6 %): EXFOR "Corrected for contributions of other isotopes in samples"; the paper describes
  the unfolding for scattering yields, *inference* that it covers σ_tot. Were weighted → now pure.
- Auchampaugh 10884005 (12C 99.95 %), Enik 41348002 (208Pb 98.3 %, "For known impurities (-(1-3)mb)"), Laptev 41517005
  (208Pb 97.2 %, "Correction for contribution of Pb-204, Pb-206, Pb-207"), Schellenberg 21171004 (18O, "CORRECTED FOR
  OTHER ISOTOPES").

Stated as NOT corrected (weights correct): Guenther 10468 ("barns per atom of the respective samples assuming 100%
isotopic enrichment", p. 1797), Green 10225 ("No correction for remaining 2% Zr isotopes"), Carlton 13605 124Sn
("per atom of tin in the sample", p. 2447), Macklin 1964 11575017 (radiogenic lead), Foster 10047 (effective
compositions of algebraic combinations), Harvey 12955 and Camarda 12981 (C/O only). All others: no statement either way
(weights applied). *Inference* (not applied): Rapaport 10817 used the ORNL samples of Harper 12791, whose Table I
compositions could replace the ≥ 90 % bound.

**Correction systematics (coordinator 12-10, item 3).** Cross-check of paper, EXFOR ERR-ANALYS / ERR-n and our record:
| subentry | paper / EXFOR statement on the correction's uncertainty | already in our record | added |
|---|---|---|---|
| 13569010 | EXFOR ERR-ANALYS "NORMALIZATION UNCERTAINTY IS <3%" (renormalised cases, paper p. 241) | 3 % normalisation (AUTHOR_NORM) | — |
| 13569018 | compensator "better than three significant figures" (p. 238) → 0.1 % | 0.5 % ⊕ 0.1 % (AUTHOR_NORM) | — |
| C0424002–008 | EXFOR DATA-ERR "Statistical uncertainty, plus uncertainty in corrections applied" | in the per-point DATA-ERR | — (would double count) |
| 13852008 | EXFOR ERR-ANALYS "Total uncertainty <2%" (not split out) | see the record's error_model | — |
| 41517005 | EXFOR "(ERR-SYS) Systematic error about 1 %" (not split out) | ERR-SYS column (per point) | — |
| 10884005 | EXFOR ERR-SYS 1.7 % (thickness 0.7, background 1, normalisation 1, dead time 0.5); none for the isotope correction | ERR-SYS | — |
| 41348002 | correction itself −(1–3) mb (≤ 0.06 % of σ); no uncertainty | — | — (negligible) |
| 14661006 | none stated (*inference*: 7.8 % × ~1 % natNi uncertainty ≈ 0.08 %) | 1 % entry term | — |
| 21171004 | "SYSTEMATIC ERRORS ARE NEGLIGIBLE" | — | — |
| C1217*, 10896002 | none stated | — | — |
No paper states a separate correction uncertainty beyond what the records already carry; nothing added.

Full audit (106 records: subentry, target, stated composition, corrected?, quote, stated correction systematic):

| subentry | target | stated composition | corrected by authors | quote | correction systematic |
|---|---|---|---|---|---|
| C0215006 | Ar-40 | [[40, 18, 0.996]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 10884005 | C-12 | [[12, 6, 0.9995]] lb=None [EXFOR SAMPLE (ENR= codes)] | yes | "Corrected for minor isotopic impurities in sample" | none stated |
| O0081002 | C-12 | [[12, 6, null]] lb=0.9 [EXFOR O0081001: 'All the targets we… | not stated | "All the targets were isotopically enriched to at least 90%." | rel. err 2% thick / 5% thin |
| O0743002 | C-12 | [[12, 6, null]] lb=0.9 [EXFOR O0743001: 'All Targets were E… | not stated | "All targets were enriched to at least 90%" | 3% accuracy |
| 10047102 | Ca-40 | [[40, 20, 0.997]] lb=None [EXFOR SAMPLE text] | no (algebraic composite; data are for s… | "(3) by combining the second group with the measurements on the natural elements, the stable isotopes Ca40, C… | contaminated samples: syst. <= 1/2 random error p… |
| 10136002 | Ca-40 | [[40, 20, 0.9997]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 10136003 | Ca-40 | [[40, 20, 0.9997]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 10136004 | Ca-40 | [[40, 20, 0.9997]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 10136005 | Ca-40 | [[40, 20, 0.9997]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 12981002 | Ca-40 | [[40, 20, 0.9987]] lb=None [EXFOR SAMPLE text] | no (chemical C,O only) | "DATA WERE CORRECTED FOR BACKGROUND, FOR CARBON AND OXYGEN IN THE SAMPLES AND DEAD-TIME." | syst 1-2% (EXFOR) |
| O0330003 | Ca-40 | [[40, 20, 0.9997]] lb=None [EXFOR SAMPLE text] | not stated | "The 40Ca and 208Pb targets were isotopically enriched to 99.97 and 99.3%" | none stated |
| 12955004 | Ca-48 | [[48, 20, 0.96]] lb=None [EXFOR SAMPLE (ENR= codes)] | no (chemical C,O only) | "The experimental data corrected for the oxygen and carbon cross sections are shown" | none stated |
| 14269003 | Ca-48 | [[48, 20, 0.923], [40, 20, 0.07]] lb=None [EXFOR SAMPLE (EN… | not stated |  | oxidation up to 1.5% (EXFOR) |
| C0462004 | Ca-48 | [[48, 20, 0.9081]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | (corrections listed: elastic, charged-particle products, reactions in detector; no isotopic) | none stated |
| 20662003 | Mg-24 | [[24, 12, 0.99]] lb=None [EXFOR SAMPLE (ENR= codes)] | not stated |  | syst 1% (24Mg) |
| C1868002 | Mg-24 | [[24, 12, 0.99]] lb=None [EXFOR SAMPLE (ENR= codes)] | not stated |  | none stated |
| 40617002 | Mo-92 | [[92, 42, 0.922]] lb=None [EXFOR SAMPLE (ENR= codes)] | not stated |  | stat only |
| C0215005 | Ne-20 | [[20, 10, 0.9995]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 14661006 | Ni-64 | [[64, 28, 0.922]] lb=None [EXFOR SAMPLE (ENR= codes)] | yes | "the cross section for 64Ni was corrected for the isotopic enrichment of our sample (92.2%) using our measure… | none stated |
| 40813042 | Ni-64 | [[64, 28, 0.769]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | sigma_t = (pi d^2 A sin(phi) / 4 W N_A) ln(N0/Np), "A is the mass number of the isotope" | thickness 0.2%, stat 0.2-1% |
| O0081011 | Ni-64 | [[64, 28, null]] lb=0.9 [EXFOR O0081001: 'All the targets w… | not stated | "All the targets were isotopically enriched to at least 90%." | rel. err 2% thick / 5% thin |
| 14661009 | O-18 | [[18, 8, 0.999]] lb=None [EXFOR SAMPLE (ENR= codes)] | no (negligible, 99.9%) | "the cross section for 64Ni was corrected for the isotopic enrichment of our sample (92.2%) using our measure… | none stated |
| 10047091 | Pb-206 | [[206, 82, 0.924], [207, 82, 0.076]] lb=None [EXFOR SAMPLE … | no (algebraic composite; data are for s… | "(3) by combining the second group with the measurements on the natural elements, the stable isotopes Ca40, C… | contaminated samples: syst. <= 1/2 random error p… |
| 10896002 | Pb-206 | [[206, 82, null]] lb=0.995 [EXFOR SAMPLE / METHOD text, rea… | yes above 70 keV (compensated); no belo… | "provide a transmission measurement for an effectively pure sample of 206Pb (i.e., >99.5%) with a thickness o… | none stated |
| 11575017 | Pb-206 | [[206, 82, 0.8837999999999999]] lb=None [EXFOR SAMPLE text] | no (total); capture yes | "Neutron total cross section for radiogenic lead (88% 206Pb). The only resonance not due to 206Pb is at 42 ke… | none stated |
| 13852008 | Pb-206 | [[206, 82, 0.8859999999999999], [207, 82, 0.085], [208, 82,… | yes (EXFOR, entry-level); paper explici… | "Corrected for contributions of other isotopes in samples (see reference for complete discussion)." | unfolding unc. 1-2% (scattering, p.106); total <2% |
| 40582002 | Pb-206 | [[206, 82, 0.91]] lb=None [EXFOR SAMPLE (ENR= codes)] | not stated |  | total 2% |
| 40813035 | Pb-206 | [[206, 82, 0.685]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | sigma_t = (pi d^2 A sin(phi) / 4 W N_A) ln(N0/Np), "A is the mass number of the isotope" | thickness 0.2%, stat 0.2-1% |
| 10047092 | Pb-208 | [[204, 82, 0.02], [207, 82, 0.278], [208, 82, 0.70200000000… | no (algebraic composite; data are for s… | "(3) by combining the second group with the measurements on the natural elements, the stable isotopes Ca40, C… | contaminated samples: syst. <= 1/2 random error p… |
| 12215003 | Pb-208 | [[208, 82, 0.9975], [207, 82, 0.0005], [206, 82, 0.002]] lb… | not stated | "Pb208 (99.75%+-0.05%), Pb207 (0.05%), Pb206 (0.2%)" | none stated |
| 13569018 | Pb-208 | [[208, 82, 1.0]] lb=None [EXFOR SAMPLE / METHOD text, read … | yes (compensator) | "the R206 sample was the proper "sample-out" compensator to obtain a true measure of sigma_T(208Pb)" | compensator 'better than three significant figure… |
| 13732002 | Pb-208 | [[208, 82, null]] lb=0.99 [assumed (Kyle 12-10; Harvey 1999… | not stated |  | none stated |
| 13735002 | Pb-208 | [[208, 82, null]] lb=0.99 [assumed (Kyle 12-10; Carlton 199… | not stated |  | none stated |
| 40813037 | Pb-208 | [[208, 82, 0.948]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | sigma_t = (pi d^2 A sin(phi) / 4 W N_A) ln(N0/Np), "A is the mass number of the isotope" | thickness 0.2%, stat 0.2-1% |
| 41348002 | Pb-208 | [[208, 82, 0.983]] lb=None [EXFOR SAMPLE text] | yes (impurities, -(1-3) mb) | "For known impurities ( -(1-3)mb) ." | none stated |
| D0356006 | Pb-208 | [[208, 82, 0.88]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | (Table II lists enrichment only; corrections described are elastic/reaction-product/detector) | thickness/uniformity 1-4% (EXFOR) |
| O0081007 | Pb-208 | [[208, 82, null]] lb=0.9 [EXFOR O0081001: 'All the targets … | not stated | "All the targets were isotopically enriched to at least 90%." | rel. err 2% thick / 5% thin |
| O0330004 | Pb-208 | [[208, 82, 0.993]] lb=None [EXFOR SAMPLE text] | not stated | "The 40Ca and 208Pb targets were isotopically enriched to 99.97 and 99.3%" | none stated |
| O0579014 | Pb-208 | [[208, 82, 0.9986]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| O0743011 | Pb-208 | [[208, 82, null]] lb=0.9 [EXFOR O0743001: 'All Targets were… | not stated | "All targets were enriched to at least 90%" | 3% accuracy |
| 13587003 | Sm-144 | [[144, 62, 0.9961]] lb=None [EXFOR SAMPLE text] | yes (Sm isotopes via natSm2O3 compensat… | "By using a compensator of 77.7 mg of natural Sm2O3 for the open beam measurements, ... an effective 144Sm en… | 4-6.5% syst (EXFOR 001) |
| 13587007 | Sm-144 | [[144, 62, 0.9647]] lb=None [EXFOR SAMPLE text] | no (96.47%; no compensator); oxygen: in… | "By using a compensator of 77.7 mg of natural Sm2O3 for the open beam measurements, ... an effective 144Sm en… | 4-6.5% syst (EXFOR 001) |
| 13587008 | Sm-144 | [[144, 62, 0.9647]] lb=None [EXFOR SAMPLE text] | Sm isotopes: paper says compensated (99… | "By using a compensator of 77.7 mg of natural Sm2O3 for the open beam measurements, ... an effective 144Sm en… | 4-6.5% syst (EXFOR 001) |
| 13587009 | Sm-144 | [[144, 62, 0.9647]] lb=None [EXFOR SAMPLE text] | Sm isotopes: as 008; oxygen NOT removed… | "By using a compensator of 77.7 mg of natural Sm2O3 for the open beam measurements, ... an effective 144Sm en… | 4-6.5% syst (EXFOR 001) |
| 14661004 | Sn-112 | [[112, 50, 0.999]] lb=None [EXFOR SAMPLE (ENR= codes)] | no (negligible, 99.9%) | "the cross section for 64Ni was corrected for the isotopic enrichment of our sample (92.2%) using our measure… | none stated |
| 40813018 | Sn-112 | [[112, 50, 0.662]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | sigma_t = (pi d^2 A sin(phi) / 4 W N_A) ln(N0/Np), "A is the mass number of the isotope" | thickness 0.2%, stat 0.2-1% |
| C0424002 | Sn-112 | [[112, 50, 0.8004000000000001]] lb=None [EXFOR SAMPLE text] | yes | "Corrected for . isotopic impurities," | none stated |
| O0579009 | Sn-112 | [[112, 50, 0.8004000000000001]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 12791002 | Sn-116 | [[114, 50, 0.0003], [115, 50, 0.0006], [116, 50, 0.9574], [… | not stated (inference: no) | (only inscattering ~1e-4 and dead-time corrections mentioned; no isotopic statement) | uncertainty 1.0-2.4% (EXFOR); none for isotopes |
| 40813019 | Sn-116 | [[116, 50, 0.862]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | sigma_t = (pi d^2 A sin(phi) / 4 W N_A) ln(N0/Np), "A is the mass number of the isotope" | thickness 0.2%, stat 0.2-1% |
| C0424004 | Sn-116 | [[116, 50, 0.9573999999999999]] lb=None [EXFOR SAMPLE text] | yes | "Corrected for . isotopic impurities," | none stated |
| C1217018 | Sn-116 | [[116, 50, null]] lb=0.9 [EXFOR C1217001: 'Data corrected f… | yes | "(sigma_R)corr, which is the value of (sigma_R)av corrected for isotope impurities in the targets." | none stated |
| O0081006 | Sn-116 | [[116, 50, null]] lb=0.9 [EXFOR O0081001: 'All the targets … | not stated | "All the targets were isotopically enriched to at least 90%." | rel. err 2% thick / 5% thin |
| O0579010 | Sn-116 | [[116, 50, 0.9573999999999999]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 10817002 | Sn-118 | [[118, 50, null]] lb=0.9 [paper (Rapaport et al. 1980, p. 5… | not stated (inference: no) | "weighed approximately 1/3 of a mole, and had an enrichment greater than 90%" | <1% each (stat, inscattering, hardening); none fo… |
| 12791003 | Sn-118 | [[116, 50, 0.0039], [117, 50, 0.004], [118, 50, 0.9715], [1… | not stated (inference: no) | (only inscattering ~1e-4 and dead-time corrections mentioned; no isotopic statement) | uncertainty 1.0-2.4% (EXFOR); none for isotopes |
| 40813021 | Sn-118 | [[118, 50, 0.85]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | sigma_t = (pi d^2 A sin(phi) / 4 W N_A) ln(N0/Np), "A is the mass number of the isotope" | thickness 0.2%, stat 0.2-1% |
| 41311010 | Sn-118 | [[118, 50, 0.73]] lb=None [EXFOR SAMPLE (ENR= codes)] | not stated |  | none stated |
| C0424005 | Sn-118 | [[118, 50, 0.9779000000000001]] lb=None [EXFOR SAMPLE text] | yes | "Corrected for . isotopic impurities," | none stated |
| C1217020 | Sn-118 | [[118, 50, null]] lb=0.9 [EXFOR C1217001: 'Data corrected f… | yes | "(sigma_R)corr, which is the value of (sigma_R)av corrected for isotope impurities in the targets." | none stated |
| O0579011 | Sn-118 | [[118, 50, 0.9779000000000001]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 10639005 | Sn-120 | [[120, 50, 0.984]] lb=None [paper (Carlton et al. 1976, pp.… | not stated (inference: no) | "Even though we employed a highly enriched sample (98.4% 120Sn), corrections had to be made for large resonan… | none stated |
| 10817003 | Sn-120 | [[120, 50, null]] lb=0.9 [paper (Rapaport et al. 1980, p. 5… | not stated (inference: no) | "weighed approximately 1/3 of a mole, and had an enrichment greater than 90%" | <1% each (stat, inscattering, hardening); none fo… |
| 12791004 | Sn-120 | [[116, 50, 0.002], [117, 50, 0.0012], [118, 50, 0.005], [11… | not stated (inference: no) | (only inscattering ~1e-4 and dead-time corrections mentioned; no isotopic statement) | uncertainty 1.0-2.4% (EXFOR); none for isotopes |
| 40813023 | Sn-120 | [[120, 50, 0.941]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | sigma_t = (pi d^2 A sin(phi) / 4 W N_A) ln(N0/Np), "A is the mass number of the isotope" | thickness 0.2%, stat 0.2-1% |
| C0424006 | Sn-120 | [[120, 50, 0.9804999999999999]] lb=None [EXFOR SAMPLE text] | yes | "Corrected for . isotopic impurities," | none stated |
| C1217022 | Sn-120 | [[120, 50, null]] lb=0.9 [EXFOR C1217001: 'Data corrected f… | yes | "(sigma_R)corr, which is the value of (sigma_R)av corrected for isotope impurities in the targets." | none stated |
| O0081005 | Sn-120 | [[120, 50, null]] lb=0.9 [EXFOR O0081001: 'All the targets … | not stated | "All the targets were isotopically enriched to at least 90%." | rel. err 2% thick / 5% thin |
| O0579012 | Sn-120 | [[120, 50, 0.9804999999999999]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| O0743010 | Sn-120 | [[120, 50, null]] lb=0.9 [EXFOR O0743001: 'All Targets were… | not stated | "All targets were enriched to at least 90%" | 3% accuracy |
| 10817004 | Sn-122 | [[122, 50, null]] lb=0.9 [paper (Rapaport et al. 1980, p. 5… | not stated (inference: no) | "weighed approximately 1/3 of a mole, and had an enrichment greater than 90%" | <1% each (stat, inscattering, hardening); none fo… |
| 12791005 | Sn-122 | [[116, 50, 0.0101], [117, 50, 0.0058], [118, 50, 0.0191], [… | not stated (inference: no) | (only inscattering ~1e-4 and dead-time corrections mentioned; no isotopic statement) | uncertainty 1.0-2.4% (EXFOR); none for isotopes |
| 13148002 | Sn-122 | [[122, 50, 0.9079999999999999]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | "Since the target was not a pure sample of 122Sn, the contributions of impurity isotopes may not be insignifi… | impurity s-wave background ~0.5 b at 50-100 keV i… |
| 40813024 | Sn-122 | [[122, 50, 0.833]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | sigma_t = (pi d^2 A sin(phi) / 4 W N_A) ln(N0/Np), "A is the mass number of the isotope" | thickness 0.2%, stat 0.2-1% |
| C0424007 | Sn-122 | [[122, 50, 0.922]] lb=None [EXFOR SAMPLE text] | yes | "Corrected for . isotopic impurities," | none stated |
| 10817005 | Sn-124 | [[124, 50, null]] lb=0.9 [paper (Rapaport et al. 1980, p. 5… | not stated (inference: no) | "weighed approximately 1/3 of a mole, and had an enrichment greater than 90%" | <1% each (stat, inscattering, hardening); none fo… |
| 12791006 | Sn-124 | [[112, 50, 0.0005], [114, 50, 0.0005], [115, 50, 0.0005], [… | not stated (inference: no) | (only inscattering ~1e-4 and dead-time corrections mentioned; no isotopic statement) | uncertainty 1.0-2.4% (EXFOR); none for isotopes |
| 13605002 | Sn-124 | [[124, 50, 0.7347]] lb=None [EXFOR SAMPLE text] | no | "The cross sections represented are per atom of tin in the sample." | impurities ~26% of target; R-matrix includes impu… |
| 14661003 | Sn-124 | [[124, 50, 0.999]] lb=None [EXFOR SAMPLE (ENR= codes)] | no (negligible, 99.9%) | "the cross section for 64Ni was corrected for the isotopic enrichment of our sample (92.2%) using our measure… | none stated |
| 40813025 | Sn-124 | [[124, 50, 0.9259999999999999]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | sigma_t = (pi d^2 A sin(phi) / 4 W N_A) ln(N0/Np), "A is the mass number of the isotope" | thickness 0.2%, stat 0.2-1% |
| C0424008 | Sn-124 | [[124, 50, 0.9671]] lb=None [EXFOR SAMPLE text] | yes | "Corrected for . isotopic impurities," | none stated |
| O0579013 | Sn-124 | [[124, 50, 0.9671]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 14261002 | Sr-86 | [[86, 38, 0.9689], [87, 38, 0.0099], [88, 38, 0.0213]] lb=N… | not stated |  | none stated |
| 13742002 | Sr-88 | [[88, 38, 0.9983]] lb=None [EXFOR SAMPLE text] | not stated | "The samples were isotopically enriched (99.83% 88Sr" | none stated |
| 10047099 | U-238 | [[238, 92, 1.0]] lb=None [EXFOR SAMPLE text] | not stated (sample stated 100% 238U) | "(3) by combining the second group with the measurements on the natural elements, the stable isotopes Ca40, C… | contaminated samples: syst. <= 1/2 random error p… |
| 10279002 | U-238 | [[238, 92, 0.9975]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 10280006 | U-238 | [[238, 92, 0.998]] lb=None [EXFOR SAMPLE text (isotopic com… | not stated |  | none stated |
| 14825005 | U-238 | [[238, 92, 0.998], [235, 92, 0.002]] lb=None [EXFOR SAMPLE … | not stated |  | syst 0.5-0.7% (EXFOR) |
| 10225018 | Zr-90 | [[90, 40, 0.9772]] lb=None [EXFOR SAMPLE text] | no | "No correction for remaining 2% Zr isotopes." (020: 5%) | none stated |
| 10225019 | Zr-90 | [[90, 40, 0.9772]] lb=None [EXFOR SAMPLE text] | no | "No correction for remaining 2% Zr isotopes." (020: 5%) | none stated |
| 10338004 | Zr-90 | [[90, 40, 0.9772]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 10468002 | Zr-90 | [[90, 40, 0.9772], [91, 40, 0.0107], [92, 40, 0.0051], [94,… | no | "Herein all cross sections are reported as barns per atom of the respective samples assuming 100% isotopic en… | minority-isotope correction stated < experimental… |
| 13736002 | Zr-90 | [[90, 40, 0.977]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 13736003 | Zr-90 | [[90, 40, 0.977]] lb=None [EXFOR SAMPLE text] | not stated |  | none stated |
| 40617005 | Zr-90 | [[90, 40, 0.972]] lb=None [EXFOR SAMPLE (ENR= codes)] | not stated |  | stat only |
| C1217014 | Zr-90 | [[90, 40, null]] lb=0.9 [EXFOR C1217001: 'Data corrected fo… | yes | "(sigma_R)corr, which is the value of (sigma_R)av corrected for isotope impurities in the targets." | none stated |
| D0356005 | Zr-90 | [[90, 40, 0.9765]] lb=None [EXFOR SAMPLE text] | not stated (inference: no) | (Table II lists enrichment only; corrections described are elastic/reaction-product/detector) | thickness/uniformity 1-4% (EXFOR) |
| O0081004 | Zr-90 | [[90, 40, null]] lb=0.9 [EXFOR O0081001: 'All the targets w… | not stated | "All the targets were isotopically enriched to at least 90%." | rel. err 2% thick / 5% thin |
| O0743009 | Zr-90 | [[90, 40, null]] lb=0.9 [EXFOR O0743001: 'All Targets were … | not stated | "All targets were enriched to at least 90%" | 3% accuracy |
| 10225020 | Zr-92 | [[92, 40, 0.9512999999999999]] lb=None [EXFOR SAMPLE text] | no | "No correction for remaining 2% Zr isotopes." (020: 5%) | none stated |
| 10468005 | Zr-92 | [[90, 40, 0.0254], [91, 40, 0.0104], [92, 40, 0.9513], [94,… | no | "Herein all cross sections are reported as barns per atom of the respective samples assuming 100% isotopic en… | minority-isotope correction stated < experimental… |
| 40617007 | Zr-92 | [[92, 40, 0.92]] lb=None [EXFOR SAMPLE (ENR= codes)] | not stated |  | stat only |
| C1217016 | Zr-92 | [[92, 40, null]] lb=0.9 [EXFOR C1217001: 'Data corrected fo… | yes | "(sigma_R)corr, which is the value of (sigma_R)av corrected for isotope impurities in the targets." | none stated |
| 40617008 | Zr-94 | [[90, 40, 0.0429], [91, 40, 0.0134], [92, 40, 0.019], [94, … | not stated |  | stat only |
| C1217017 | Zr-94 | [[94, 40, null]] lb=0.9 [EXFOR C1217001: 'Data corrected fo… | yes | "(sigma_R)corr, which is the value of (sigma_R)av corrected for isotope impurities in the targets." | none stated |
| O0081021 | Zr-96 | [[96, 40, null]] lb=0.9 [EXFOR O0081001: 'All the targets w… | not stated | "All the targets were isotopically enriched to at least 90%." | rel. err 2% thick / 5% thin |

## C. Natural samples in their own files

Natural samples are written to the element's `X_0` file (EXFOR A = 0, the naming of every corpus: C_0, O_0, Si_0,
Ca_0, Pb_0, ...), never under the dominant isotope (`NATURAL_IN_OWN_FILE`): the ≥ 90 % light rule
(`LIGHT_NATURAL_AS_ISOTOPE`) and natural Ca → 40Ca are retired. The 12C / 16O / 28Si evaluation-set labels cover the
isotope's and the natural element's file (`same_element_targets`: Abfalterer, Finlay and Pruitt measured natural
carbon). The light structure settings (12C 2.08–4.5 MeV band, 16O 4.5 MeV) apply to the natural files too. Hold-out:
natural U → U_0 (compared with the 238U reference); natural Th stays 232Th (mononuclidic, 99.98 %).

## D. Pruitt water samples

14661010 (16O) and 14661009 (18O) are in training (`PRUITT_WATER_HOLDOUT = False`) with two scale components: `14661`
1 % (entry) and `14661/water` 5 % (shared by both). Observed offset of 14661010 against the accepted 16O members: −5.6 %.

## E. High-energy drift: arbitration with independent data

Method, inventory and per-set ratios: `docs/elm_integral/drift_arbitration/` (E_report.txt, E_inventory.tsv,
E_ratios.tsv). Ratios at the independent sets' energies, overlapping energies only; median per band.

| band (MeV) | independent data | Pruitt / indep. | Finlay or Abfalterer / indep. |
|---|---|---|---|
| 30–100 | Harwell (Bowen 21103, Taylor 21378), C, Pb | 0.997–1.008 | 1.013–1.029 |
| 100–150 | Harwell, Tufts 11514, Harvard 11151/13850 | 0.99–1.01 | 1.01–1.04 |
| 150–200 | Franz 22117 (PSI): C / Pb / O | 0.992 / 0.972 / 0.934 | 1.022–1.042 / 1.025 / 0.980 |
| 200–250 | Franz: C / Pb / O | 0.921 / 0.941 / 0.875 | 1.000–1.028 / 1.022 / 0.957 |
| 250–300 | Franz: C / Pb / O | 0.899 / 0.940 / 0.875 | 0.969–0.989 / 1.030 / 0.975 |
| 270 | Berkeley Fox 11175 / De Juren 11176: C, O, Sn, Pb | 0.85–0.92 | 0.93–1.00 |
| 300–600 | Franz, Schimmerling 10082, Ashmore 21680, Nedzel 13568 | 0.86–0.97 | 0.95–1.05 |

Finding (*inference*): the drift is in Pruitt. From the 30–100 MeV anchor to 250–300 MeV Pruitt falls ~10 % (C) and
~8 % (Pb) against the independent data; Finlay C ~3 %, Abfalterer C ~2 %, Abfalterer Pb ~1 %: at least ~3/4 of the
~9 % Pruitt/LANSCE-analog difference is Pruitt's; a ≤ 3 % analog-family part (C only) is not excluded. Support strong
for C, Pb, O; moderate for Sn; weak for Ni (no independent Ni at 120–370 MeV); no independent Ca above 100 MeV.
Caveats: Franz starts at 160 MeV (its normalisation is not tied to 30–100 MeV); 2–3 Franz points per band; old
broad-spectrum single points. Separately, Abfalterer natPb sits a constant 2–3 % above every independent Pb set.

Interim model (as instructed, until Kyle decides): zero-mean shape modes, 0 at 100 MeV, linear to 9 % at 300 MeV
(`HIGH_E_DRIFT_FRACTION`), one per Pruitt run configuration (`14661/sn_o/...`, `14661/ni_rh/...`,
`14661/config_not_stated/...`) and one shared by Finlay 13569 + Abfalterer 13753 (`lanl_analog/high_energy_drift`);
`normalization_components` only (kind "shape", `zero_mean: true`), never in y_err. Option for Kyle: given the finding,
the analog-family width could be reduced to ~3 % and the Pruitt width kept at 9 % (one line each).

## F. Resonance-region self-shielding

Model: a transmission sample of optical depth τ = n·σ̄ (n atoms/b) measures σ_eff = −ln⟨T⟩/n < ⟨σ⟩ when σ fluctuates
within the resolution; the bias is δ(E) = τ(E)·s(E), with s(E) the bias per unit optical depth. Calibration (Perey
natNi 10342002, 0.2304 atoms/b vs 10342003, 0.9211 atoms/b; I = 0.05E averages; `build/s4/scripts_d/ss_cal2.py`):

| E (MeV) | thick/thin − 1 | Δτ | s | φ_I (thin, 5 %-of-E fluctuation) |
|---|---|---|---|---|
| 0.20–0.41 | −7.7 % | 3.4 | 0.023 | 8.4 % |
| 0.41–0.81 | −7.9 % | 2.4 | 0.034 | 8.8 % |
| 0.81–1.63 | −9.1 % | 2.2 | 0.041 | 3.4 % |
| 1.63–3.26 | −5.3 % | 2.2 | 0.024 | 0.9 % |
| 3.26–6.51 | −1.4 % | 2.5 | 0.006 | 0.6 % |
| 13–26 | −0.9 % | 1.7 | 0.006 | 0.7 % |

The 5 %-of-E fluctuation does NOT predict s (s/(φ_I²/2) runs from 6 to 550 between 0.2 and 3 MeV), nor does the point
scatter of the thin set (κ 0.3–8): the shielding comes from structure inside the resolution. So s is taken from the
pair as an envelope: s = 0.04 below 1.63 MeV, 0.024 to 3.26 MeV, 0 above (the 0.5–1 % residual above 3 MeV is within
the two samples' normalisations). Check with the natZr thickness series (Salah 12940004–009, 0.001–0.007 atoms/b,
τ ≤ 0.1): set-to-set scatter ±10–30 % at 20–450 keV with no thickness trend, consistent with δ ≤ 0.4 %.
Carried as a zero-mean shape component `<subentry>/self_shielding` (form "tabulated": `E_MeV`, `fraction_profile`,
capped at 30 %) on every σ_tot record below min(smooth_min, 3.26 MeV), training and hold-out. Thickness: parsed from
the EXFOR SAMPLE text (atoms/b, b/atom, atoms/cm²) into `sample_thickness` on every σ_tot record (`"not stated"`
otherwise); unstated → τ = ln 2 (the common "about 50 % transmission" choice). Thin samples preferred: a set whose
shielding at 1 MeV exceeds its entry's thinnest set (same target) by > 1 % is not used by default below 3.26 MeV
(Perey 10342003). Limitations: one calibration pair (natNi); s may differ for nuclei with sparser resonances (it is an
envelope, not a fit); the CaF2 / oxide samples count only the element's atoms.

## G. 88Sr and 144Sm (Kyle 12-10: drop if not usable)

Details: `docs/elm_integral/g_88sr_144sm.txt`. Set aside (`SET_ASIDE`), one line each:
- 13742002 (88Sr, Koehler 2000): ends at 0.171 MeV, resolved resonances (D0 = 23.7 keV), no usable average (E_low none).
  No 88Sr σ_tot above 0.17 MeV in EXFOR except Dyumin's single 14.2 MeV point. 88Sr is served by the natural Sr sets
  (Sr_0, 82.6 % 88Sr, composition weights): Malan 10511002 (75–879 keV), Miller 11712006, Newson 11834004, Foster
  10047104 (2.3–14.8 MeV), Kent, Coon, Kuijper, Mazari, Ortega, Hildebrand (one to few points).
  Koehler's transmission subentries (13742003, 007) as −ln T/n read 1–1.7 b below natSr (thick sample): not usable.
- 13587003, 13587008, 13587009 (144Sm, Macklin 1993, thick Sm2O3 sample 0.00691 atoms/b): 008 − 007 = +4.6 to +6.2 b
  at 20–190 keV (additive; ratio 0.94 → 0.57), the 16O resonances at 0.434, ~1.0 and 1.31 MeV appear at full size
  (009: 27.0 b at 420–450 keV vs ~11 b around): *inference*, the oxygen (1.5 O / Sm, ≈ 1.5 σ(16O) ≈ 5.5 b) was not
  subtracted. A thickness or units error would be multiplicative; self-shielding goes the other way. 009 is also 13 b at
  10–23 MeV against 5.1 b at 14.2 MeV (Dyumin). Not usable without an oxygen subtraction (fix proposed in the G file:
  subtract 1.45 σ(16O) + 0.009 σ(H), mask 16O windows, cut 009 above 3 MeV).
- 13587007 (144Sm, thin capture disk, 0.00161 atoms/b): per-point errors ~100 %, < 0.2 MeV only, resolved resonances.
- 40302009 (Dyumin, 144Sm single point): composition not stated (A, excluded).
144Sm σ_tot is then empty for training.

## H. Per-set low-energy systematics

`LOW_E_SET_SYSTEMATIC` (zero-mean shape components, form "step below E_max"):
- Harvey 13732002 (ORELA 208Pb): 10 % below 1.5 MeV — ~10 % above Carlton 13735002 at 0.6–1.1 MeV; NE110 vs 6Li-glass
  detectors, similar thickness (0.169 vs 0.186 atoms/b): detector / background, not thickness. Also flagged.
- Johnson 10721002 (ORNL Ca): 8 % below 2.5 MeV — 6–11 % above Perey / Schwartz at 0.6–2.5 MeV; cause not identified.
  (Johnson is now excluded by A unless Kyle accepts natural Ca; the systematic is ready if it returns.)

## I. Approved defaults

- 13735 pinned to training (`split.ANCHOR_ENTRIES`).
- `CALIBRATION_MIN_FRACTION = 0.001`.
- X = 5 % (`FLUCTUATION_THRESHOLD`); per-target limits from the averaging REPORT's E_low table (f = 0.05) in
  `E_LOW_TABLE`: `regions.limit_details.default_use_from_MeV` = E_low, the reader's default-use limit
  (`selection.default_use_e_range_MeV`); points are written from E_low / 2, one factor-2 bin below (the table's ±1 bin).
  40Ca (and natural Ca) 2.56 MeV. E_low none (48Ca, 88Sr, 144Sm): written from the I ≤ 0.3E guard, used from 3 MeV.
  Targets without a table value: written from min(5 D0 / f, ENDF resolved top), used from where the fluctuation
  (fluctuation.boundary) falls below X = 5 %. The I = 0.5 MeV heavy rule and the review-C 208Pb range are retired.

## J. RIPL-3 D0 from Kyle's Nook repository

Clone: `~/nook` at 7a911c52ab9028cedd9b7980002831a7df67eeff (outside nnd), `data/ripl3/resonances/resonances0.dat`
(md5 724bae3cbe723bff5603515e2397daf4), `resonances1.dat`, `resonances.readme` (A = target mass number).
`scripts/make_resonance_limits.py` reads it (`NN_RIPL3_DIR`; refuses another Nook commit) and writes D0 with the
provenance in the header; the replaced TALYS value is kept as `D0_talys_eV`. Differences: none for any target isotope
except 115Sn (TALYS 46 eV; no RIPL-3 row). *Inference:* the TALYS structure/resonances copy already carries the RIPL-3
values (listed by the compound nucleus). 48Ca has no D0 in either (the 44Ca fallback stays available in `_heavy_limit`).

## K. x4i3 fix (Kyle's fork, master c54a129 = a7cd216 tree)

- Pinned in `pyproject.toml` (uv source; exfor_tools gets it through the environment; its own requirement is unchanged).
- Index rebuilt with the fork in a NEW directory (`.../x4db/x4i3fix-a7cd216/X4-2025-12-31`, db/ symlinked to the shared
  unpack; `build/s4/x4i3fix/build_index.py`): 26,820 files, 17 erroneous entries (old index: 1008). The shared database
  is untouched. A stray `X4-2023-12-31` tag file in the new directory was removed (it made manifests read 2023).
- Full rebuild of every corpus (`build/s4/rebuild_all_corpora.slurm`, `rebuild_stage2.slurm`); diff of the whole tree
  against cc7a731: `docs/elm_integral/k_full_rebuild_diff_vs_cc7a731.txt`. Only the ELM / ELM-light INTEGRAL sectors are
  committed; angular, KDUQ, CHUQ, test, sm3 were restored to cc7a731 because the rebuild breaks downstream steps:
  - new records need TALYS runs before `talys_compound apply` works (elm 12935013 208Pb 14.6 MeV; elm_light elastic
    1.05 MeV; KDUQ 21123003/006/007/008 at 96 MeV; D0337003 energies) → `*_direct` sectors not rebuilt;
  - entry 12191 (Day 206/208Pb elastic) now reaches exfor_tools and raises (AttributeError total_len): screened out by
    `elm_curate._query_screened` (listed), which loses 12191007/011 (6 records) that the old build had;
  - D0295002/006/010 (30 MeV Zr/Mo elastic) leave elm elastic and sm3's pick fails; KDUQ D0295002 y_err changes 0.3 %
    vs 9.5 % (the old 9.5 % matches the raw DATA-ERR1);
  - KDUQ: 26 neutron-elastic records gone (13638002, 12796003/004, 12797003, 12805003/004: "subentry not present"),
    4 added (21123), 19 proton_reaction added (O0150, O0475, O0732, O0741, O1948), 1 neutron_total (10791002).
- Attribution (checked): x4i3 1.2.4, the fork with line 256 reverted to [0:67], and the fork itself parse 13638 (no
  data sets), 12796 and D0295002 identically on the current database files. So these KDUQ / D0295 changes are NOT the
  one-line fix; they come from the database files differing from those the committed corpora and the old index were
  built from (*inference*: the shared db/ tree was replaced after the Feb 2026 index build: the old index points at
  `/mnt/home/beyerkyl/x4db/unpack_exfor-2025/exfor-2025/db`, which no longer exists; db/ mtime 2026-08-25; e.g.
  40617.x4 now uppercase "ZR-94 CONTENT IS 92.2 PERCENT" and no "ZR-100"; C0132010 has no E-EXC 11.9 row). Five tests
  fail identically with x4i3 1.2.4 + the old index (test_reader_errors [elm_light, kduq_evaluated], test_retrieve
  bounded scattering 12797003, test_pn_high_energy C0132010; the 40617008 regex is fixed). Needs Kyle: which EXFOR
  tree is canonical.
- Integral sectors, newly readable with the fix (in the committed data, default_use as curated): σ_tot 11599047 (elm),
  10791002, 10791010, 12886002, 20742002/003, 22027002, 22075221 (elm_light); σ_R O0150002/007/008, O0475005/006,
  O0732005/006, O0741008/015/016/017/019 (elm), F1165002, O0475002, O0732002, O0741003 (elm_light). Value changes in an
  existing integral record: 40617008 (Zr-94) y now equals the raw file (10.18, 9.72, 10.18, 8.79 b; was 12.74, 8.79,
  9.52, 8.48 — *inference*: the old index served another file version); 40709004 (Mg) y_err 0.050 → 0.0549. No other
  value changed at common energies.
- Not done (next agent): a clean K-only diff needs the baseline `build/s4/rebuild_baseline.slurm` (same code, fork
  with [0:67] in `build/s4/x4i3fix/x4old`, old index) run on a copy of data/, then TALYS runs for the new systems
  before the angular / KDUQ / sm3 corpora are committed.

## L. Rebuild on the restored 2025 EXFOR tree; Kyle's 12-10 answers; review fixes (fourth agent, 12-10)

The K section above was built on the mixed 2023/2025 tree (incident 09:56) and is superseded by this section; its
diff file is removed. Everything here is rebuilt on a real copy of the 2025 split under scratch (handover, last
section).

**Indexes.** Fork c54a129 ([0:66]): 1,399,872 index rows, 15 erroneous entries. Same fork with line 256 at [0:67]:
1,271,111 rows, 1008 erroneous, row-identical to the shared February index (0 rows differ). No download in any log.

**K-only diff** (same code b269087; [0:67] + its index vs [0:66] + its index; `rebuild_1210/K_only_diff.txt`):
193 records added, 0 removed, 0 changed in any corpus. The fix only makes multi-line-row entries readable; it moves no
value of an existing record. Added: KDUQ (and evaluated, direct) 21123003/006/007/008 (n elastic 96 MeV), 10791002,
19 sigma_R (O0150, O0475, O0732, O0741, O1948003); test 32673002 (Fe n elastic); elm sigma_tot 11599047, elm sigma_R
O0150002/007/008, O0475005/006, O0732005/006, O0741008/015/016/017/019; elm_light sigma_tot 10791002/010, 12886002,
20742002/003, 22027002, 22075221, 23755003/004/005 (pointer 2); sigma_R O0475002, O0732002, O0741003; elastic
20007002-032 (12C n, 0.5-2 MeV), 21123002, 22075177, 22075202, D0294002 (24Mg p 49.5), E0823003-006 (28Si p 45-60).
The previous agent's KDUQ losses (13638, 12796/7, 12805), D0295, 12191, the 40617 assays and values (40617008 y back to
12.74/8.79/9.52/8.48 b) were the overwritten database, not the fix: all restored (no change vs cc7a731).

**Decisions diff** (cc7a731 -> same code with [0:67], `rebuild_1210/decisions_diff_vs_cc7a731.txt`): only integral
sectors change (KDUQ, CHUQ, test, sm3, every angular sector: 0 changes; one elm_light elastic record dropped by rule,
14784003 at 1.3 MeV). 592 records changed (313 file moves to X_0, 243 default-use ranges, 275 component lists, 72
compositions, 62 value-array lengths from the E_low writing rule), 24 elm sigma_tot sets no longer written (every point
below E_low / 2). Default use False -> True: 11497030, 11794007, 40075008, 40935005/007/008, 41005027-031, 41307003,
14661009/010, 21171004; True -> False: 13587003/007/008/009 (144Sm), 13742002 (88Sr). Total cc7a731 -> this head:
`rebuild_1210/total_diff_vs_cc7a731.txt`. Default-use points per target: `default_use_points.md`.

**Kyle's answers, each a switch in `elm_integral.py` (last section) with tests:**
- Johnson 10721002 -> Ca_0, natural, composition-weighted, 8 % shape step below 2.5 MeV (`JOHNSON_AS_NATURAL_CA`).
- Musaelyan 41005027-031 -> sibling assays 41005032-036 (97.8 / 98.5 / 99.6 / 95.7 / 97.2 %), flagged "assay from
  sibling subentry" (`MUSAELYAN_SIBLING_ASSAY`, `SIBLING_ASSAY`).
- 98 % rule: the 19 silent C / O records natural (X_0) (`SILENT_CO_AS_NATURAL`); also the newly readable silent carbon
  22075221 and O0741003.
- 144Sm: every Macklin set set aside (13587003/007/008/009; Dyumin 40302009 unknown); 88Sr Koehler set aside.
- Drift shape modes, kind "shape" only, 0 below 100 MeV, linear to 300 MeV: Pruitt 9 % per run configuration, LANSCE
  analog Finlay 13569 + Abfalterer 13753 5 % (`HIGH_E_DRIFT_FRACTION_PRUITT / _ANALOG`).
- Finlay 13569010: `renormalised_by_authors` (+2 % to ORNL Ca, p. 243), not `composition_corrected_by_authors`; 3 %
  normalisation kept (`AUTHOR_RENORMALISED`).

**Review fixes.** Thin-preferred rule: stated thickness, used siblings only, overlapping default-use spans below
3.26 MeV, ratio > 1.1 AND extra shielding at 1 MeV (delta n x sigma(thin sibling) x s) > 1 %. Result: 86Sr 14261002
no longer affected (identical 0.4916 atoms/b, 003 unused); Green natNi 10225023 kept (0.8 %). Still "thicker":
Perey natNi 10342003 (8.8 %), Green natZr 10225015/016 (0.1918 vs 0.137 atoms/b, 1.4 %), 13766003 (1.8 %);
12853014/016 (1.8 / 3.2 %) were flagged at this point and are no longer (section M: author self-shielding
correction); 12882006/007 were never flagged (an error in the first version of this text). Thickness overrides (`THICKNESS_OVERRIDE`): 20302008 0.1002
atoms/b (9.984 is b/atom: 1.18 cm graphite ~ 0.10 atoms/b, inference), 12715003 4.91 atoms/b (carbon samples 4.91 /
3.20, not CH2 12.83).

**Newly readable sets, verdicts** (`build/s4/scripts_e/ratio.py`, energy-weighted bin averages):
- Meyer O0475002/005/006, Gooding O0732002/005/006: set aside (Kyle).
- Cierjacks 20742002/003 (KfK C / O): within +-0.7 % (C) / +1.5-2.3 % (O) of Finlay / Abfalterer / Pruitt to 18 MeV,
  then C +2 % (20-24), +3.5 % (26-30), +4.7 % (31-32), last point +12 %; O -1 to -3 % above 22 MeV. Not only an edge:
  default use <= 20 MeV (`CIERJACKS_MAX_MEV`; proposal; now 18 MeV, section M).
- Weigmann 10791002 vs 010 (ORELA natMg, two runs of one sample): energy-weighted averages agree < 0.1 % in every bin
  0.5-41 MeV, point-ratio median 1.000; the reported 3-5 % was a point-mean artefact. Both kept, one norm group.
- Weigmann 22027002 (natSi): a second compilation of the measurement in 22072010 (same paper PRC 36, 585, same 0.07356
  atoms/b sample; point-ratio median 1.000 at 3437 common energies). Set aside as a duplicate; its "2-5 % low at 3-6
  MeV" is the accepted member 22072010's offset (proposal).
- 12886002 (34S, 0.48-1.54 MeV): set aside (below the light windows).
- Junghans 2020 23755003/004/005 (nELBE C / O / Ne, pointer 2): C, O within +-2-5 % of Finlay / Larson / Perey at
  4.5-12 MeV in structured bins; kept. Ne: no reference above 4.5 MeV.
- 11599047 (Bilpuch natPb, 3 points 0.32-0.35 MeV): below the natPb default range (0.64 MeV); not used.
- Wilkins & Igo O0741 (10 MeV sigma_R): Ni 0.666 / 0.700 b vs D0314006 0.655 b at 10.2 MeV; Zr 0.79 vs D0534007 0.88 b
  at 9.2 MeV; Sn, Mo, Pb without a neighbour; errors 6-14 % (Pb 68 %): kept, flagged. Turner O0150 (28.5 MeV) agrees
  with neighbours (40Ca +4 %, 120Sn -1 %, 208Pb +3 %) but has no stated composition: excluded until the paper is read.
- elm_light angular (outside the integral scope, minimal handling so the suite passes): T0066002/003 dropped (16O(p,p)
  scan across the isospin-forbidden T = 3/2 resonance at 11.26 MeV); near-duplicate rule: 14784003 at 1.3 MeV (vs
  20007017) and E0823002 at 65 MeV (vs E0166008) dropped. 20007, 21123002, 22075177/202, D0294002, E0823003-006 kept by
  the existing elm_light rules, not reviewed further.

**E_low refresh** (f = 0.05, k = 5, X = 5 %, `rebuild_1210/elow_table_refresh.md`): unchanged for 208Pb 1.28, natPb
0.64, 40Ca 2.56, natCa 2.56 (own group now), 90Zr 0.64, natNi 1.28, 64Ni 3.25, 112Sn 3.89, 120Sn 0.04, 122Sn 0.08, natSn
0.02; none for 48Ca, 88Sr, 144Sm. Applied: 206Pb 1.28 -> 0.754, natZr 0.64 -> 0.471 (both at the written-data start;
same as the 8e71a8e values). Caveat: points are written only down to E_low / 2, so this refresh cannot go below half the
current table (124Sn walks to 3.89 because Carlton 13605002 at 0.16-0.32 MeV is no longer written; table keeps 2.56). A
full refresh needs a build that writes all points to the floor.

**Tests.** Full suite at this head on the fixed index: 420 passed, 0 failed (the 5 that failed at 9cc1f9e pass). The
[0:67] baseline at the same code: 417 passed, 3 failed (keys of records only the fix makes readable).

**Shared EXFOR tree (read only, not touched by this agent):** during this work it changed again: db/A00/A0001.x4
missing (A00 mtime 12:54) and db/rec/ removed (db mtime 13:35); db/index.tbl (0 bytes, Aug 25) present. The scratch
copies were verified identical to it before those changes except A0001.x4 (a Cd(p,n) activation entry, not used).

## M. Review of the rebuild and Kyle's answers (12-10, later)

Rule (Kyle): a set's energies are dropped only where another default-use set of the same sector and target has a
point in every factor-1.25 bin (`DROP_ONLY_WHERE_COVERED`, `integral_curate.unique_coverage`); where a set gives unique
coverage it is kept there with a systematic. Coverage checks (all fully covered, so trimmed / dropped):
Cierjacks 20742002 (C) and 20742003 (O) above 18 MeV (C is already +1-1.6 % at 18-20 MeV; covered by Finlay,
Abfalterer, Pruitt and others to 300 MeV); 22027002 over 1.75-6 MeV (22072010, Schwartz, Perey, Harvey; 99.3 % of its y
values are identical to 22072010: dropped); thin-preferred below 3.26 MeV for Green natZr 10225015/016 (1.4 %), Perey
natNi 10342003 (8.8 %), Harvey natSi 13766003 (1.8 %).
- Weigmann natMg: 10791002 and 10791010 are not independent (identical y at every point below 0.1 MeV, 38-74 % at
  0.1-2 MeV). 10791002 kept: documented error budget (ERR-S plus a 3 % systematic correlated over the range, detector,
  corrections; approved by Larson); 10791010 (J. Harvey's CD, only an "absolute uncertainty", default 5 % norm) is used
  only above 39.807 MeV, where 10791002 has no points.
- 12715003: 'C 4.91 AND 3.20 ATOMS/B' are b/atom (as 20302008): 0.204 and 0.3125 atoms/b (the larger used).
- Parser: "X AND Y ATOMS/BARN" now gives both values (12853016: 0.0646 and 0.1649).
- Poenitz & Whalen 12853 (12853001: "corrected for ... resonance self-shielding"): no self-shielding mode, no
  thin-sample preference, flag `self_shielding_corrected_by_authors` (`AUTHOR_SELF_SHIELDING_CORRECTED`).
- Green natZr 10225015/016/017: kept, composition "compound" with a Zircaloy note (grade not stated); estimated bias
  <~ 0.3 % (inference: ~1.1 at.% Sn at sigma_Sn / sigma_Zr ~ 1.1-1.3, ~0.4 at.% Fe / Cr / Ni at ~0.5-0.7 sigma_Zr).
  10225015/016 keep the (covered) thin-preferred trim below 3.26 MeV.
- Silent carbons O0475002 / O0732002: natural (still set aside). Dead switch `DROP_144SM_SIGMA_TOT` removed.
- Pruitt C / Pb 14661014 / 015: own 9 % drift mode `14661/config_not_stated`, flagged for Kyle (run configuration not
  stated in the paper).
- New lab-frame angular sets 20007002-032, 22075177 / 202, E0823003-006: `selection.default_use = False`
  (`elm_light.LAB_FRAME_HOLDOUT`); no angle or frame handling changed (a possible lab-frame Jacobian issue is being
  checked separately).
- Split v3 (`split.DRAW = "per_group_hash"`): each free group is held out iff its own seeded hash u < 0.2 (not the only
  free group of its stratum, <= max_fraction), so adding or removing groups no longer moves unrelated ones (unit test).
  The switch itself reshuffles once: 77 role changes vs 9cc1f9e (68 hold-out -> train, 9 train -> hold-out), and the
  hold-out point shares become e.g. elm sigma_tot 5 %, elm_light sigma_tot 19 %, elm elastic 36 %, elm_light elastic 9 %
  (point shares are no longer targeted). For Kyle: accept the shares, or weight the hash threshold by points.
- E_low: not refreshed further; a proper refresh needs an input build with the E_low / 2 write cut switched off.
- Diffs with every field compared (`build/s4/scripts_e/diff_trees.py`, deep compare, floats within 1e-12):
  K-only 193 added, 0 changed, 0 removed; decisions vs cc7a731: 760 integral records changed, 29 kduq_evaluated_direct
  proton_reaction records (CE fields, TALYS re-run), 26 removed (24 below E_low / 2, 14784003 and its direct copy).
- Full suite at this head: 424 passed.
