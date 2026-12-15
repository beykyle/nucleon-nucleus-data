# Review log: one row per system (Kyle's verdicts)

Kyle reviews the curated corpora one system at a time from its dossier (`scripts/make_dossiers.py`; the executed
HTML, `<out>/<corpus>/<system>.html`, is never committed; docs/PIPELINE.md, Review tools). Record the verdict
per system here: `ok`, `changes` or `hold`; list subentry-level actions (each change becomes a switch in
`nn_corpora.decisions` with a test, rebuilt in batches) and the date. Leave cells empty until reviewed.

Columns: *records* = records in the corpus files (all sectors, `*_direct` copies included); *verdict*; *actions*
(subentry: action and reason); *date*; *notes*.

Verdicts per data set: fill in the dossier's `<stem>_verdicts.csv` (`scripts/review.py`; one row per data set, the
columns verdict, action and note) and merge it with `python scripts/review.py --merge-verdicts CSV ...`: the rows with
a verdict go to the section "Verdicts per data set" at the end of this file, one row per (corpus, system, data set,
sector).

## elm (32 systems)

| system | records | verdict | actions | date | notes |
|---|---|---|---|---|---|
| natCa (`Ca_0`) | 34 |  |  |  |  |
| 40Ca (`Ca_40`) | 182 |  |  |  |  |
| 42Ca (`Ca_42`) | 24 |  |  |  |  |
| 44Ca (`Ca_44`) | 39 |  |  |  |  |
| 48Ca (`Ca_48`) | 58 |  |  |  |  |
| natNi (`Ni_0`) | 45 |  |  |  |  |
| 64Ni (`Ni_64`) | 42 |  |  |  |  |
| natSr (`Sr_0`) | 7 |  |  |  |  |
| 86Sr (`Sr_86`) | 3 |  |  |  |  |
| 88Sr (`Sr_88`) | 4 |  |  |  |  |
| natZr (`Zr_0`) | 38 |  |  |  |  |
| 90Zr (`Zr_90`) | 112 |  |  |  |  |
| 92Zr (`Zr_92`) | 68 |  |  |  |  |
| 94Zr (`Zr_94`) | 21 |  |  |  |  |
| 96Zr (`Zr_96`) | 8 |  |  |  |  |
| natMo (`Mo_0`) | 30 |  |  |  |  |
| 92Mo (`Mo_92`) | 269 |  |  |  |  |
| 94Mo (`Mo_94`) | 219 |  |  |  |  |
| natSn (`Sn_0`) | 41 |  |  |  |  |
| 112Sn (`Sn_112`) | 10 |  |  |  |  |
| 116Sn (`Sn_116`) | 46 |  |  |  |  |
| 118Sn (`Sn_118`) | 38 |  |  |  |  |
| 120Sn (`Sn_120`) | 97 |  |  |  |  |
| 122Sn (`Sn_122`) | 26 |  |  |  |  |
| 124Sn (`Sn_124`) | 36 |  |  |  |  |
| natBa (`Ba_0`) | 8 |  |  |  |  |
| 138Ba (`Ba_138`) | 5 |  |  |  |  |
| 144Sm (`Sm_144`) | 6 |  |  |  |  |
| 148Sm (`Sm_148`) | 13 |  |  |  |  |
| natPb (`Pb_0`) | 77 |  |  |  |  |
| 206Pb (`Pb_206`) | 35 |  |  |  |  |
| 208Pb (`Pb_208`) | 168 |  |  |  |  |

## elm_light (19 systems)

| system | records | verdict | actions | date | notes |
|---|---|---|---|---|---|
| natC (`C_0`) | 167 |  |  |  |  |
| 12C (`C_12`) | 2369 |  |  |  |  |
| 14C (`C_14`) | 25 |  |  |  |  |
| natO (`O_0`) | 50 |  |  |  |  |
| 16O (`O_16`) | 718 |  |  |  |  |
| 18O (`O_18`) | 119 |  |  |  |  |
| natNe (`Ne_0`) | 3 |  |  |  |  |
| 20Ne (`Ne_20`) | 54 |  |  |  |  |
| natMg (`Mg_0`) | 39 |  |  |  |  |
| 24Mg (`Mg_24`) | 362 |  |  |  |  |
| 26Mg (`Mg_26`) | 207 |  |  |  |  |
| natSi (`Si_0`) | 38 |  |  |  |  |
| 28Si (`Si_28`) | 5824 |  |  |  |  |
| 30Si (`Si_30`) | 4 |  |  |  |  |
| natS (`S_0`) | 25 |  |  |  |  |
| 32S (`S_32`) | 145 |  |  |  |  |
| 34S (`S_34`) | 28 |  |  |  |  |
| natAr (`Ar_0`) | 5 |  |  |  |  |
| 40Ar (`Ar_40`) | 30 |  |  |  |  |

## elm_test (39 systems)

| system | records | verdict | actions | date | notes |
|---|---|---|---|---|---|
| 9Li (`Li_9`) | 1 |  |  |  |  |
| 11Li (`Li_11`) | 1 |  |  |  |  |
| 9Be (`Be_9`) | 2 |  |  |  |  |
| 10Be (`Be_10`) | 1 |  |  |  |  |
| 11Be (`Be_11`) | 2 |  |  |  |  |
| 14Be (`Be_14`) | 1 |  |  |  |  |
| 13B (`B_13`) | 1 |  |  |  |  |
| 14B (`B_14`) | 1 |  |  |  |  |
| 15B (`B_15`) | 1 |  |  |  |  |
| 17B (`B_17`) | 1 |  |  |  |  |
| 15C (`C_15`) | 1 |  |  |  |  |
| 16C (`C_16`) | 1 |  |  |  |  |
| 19C (`C_19`) | 1 |  |  |  |  |
| 20C (`C_20`) | 1 |  |  |  |  |
| 22C (`C_22`) | 1 |  |  |  |  |
| 17F (`F_17`) | 1 |  |  |  |  |
| 21F (`F_21`) | 1 |  |  |  |  |
| 22F (`F_22`) | 1 |  |  |  |  |
| 23F (`F_23`) | 1 |  |  |  |  |
| 24F (`F_24`) | 1 |  |  |  |  |
| 17Ne (`Ne_17`) | 3 |  |  |  |  |
| 23Ne (`Ne_23`) | 1 |  |  |  |  |
| 24Ne (`Ne_24`) | 1 |  |  |  |  |
| 25Ne (`Ne_25`) | 1 |  |  |  |  |
| 26Ne (`Ne_26`) | 1 |  |  |  |  |
| 25Na (`Na_25`) | 1 |  |  |  |  |
| 26Na (`Na_26`) | 1 |  |  |  |  |
| 27Na (`Na_27`) | 1 |  |  |  |  |
| 28Na (`Na_28`) | 1 |  |  |  |  |
| 29Na (`Na_29`) | 1 |  |  |  |  |
| 29Mg (`Mg_29`) | 1 |  |  |  |  |
| 30Mg (`Mg_30`) | 1 |  |  |  |  |
| 31Mg (`Mg_31`) | 1 |  |  |  |  |
| 32Mg (`Mg_32`) | 1 |  |  |  |  |
| 136Xe (`Xe_136`) | 1 |  |  |  |  |
| natSm (`Sm_0`) | 6 |  |  |  |  |
| 232Th (`Th_232`) | 3 |  |  |  |  |
| natU (`U_0`) | 1 |  |  |  |  |
| 238U (`U_238`) | 5 |  |  |  |  |
