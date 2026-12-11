# Split v4 (stratified hash): train / hold-out by points, sets and groups

> **Historical (12-10).** Kyle 12-10 (design): the train / hold-out split is not fixed in nnd. The manifest this report
> describes was removed from the repository at the schema change (it is in git history at f8b6a58); the split moves to
> the calibration (B2 split tool, ported from `src/nn_corpora/split.py`, which the build no longer runs). nnd records
> carry the split-ready metadata instead (`curation` block, docs/RECORD_SCHEMA.md).

Manifest `docs/split/split_manifest.json` (version 4, draw stratified_hash, seed s4-2026-12, fraction 0.2, max 0.4, point cap 100) compared with `git:3dd5ff5:docs/split/split_manifest.json` (v3, draw per_group_hash) and the stage-1 final runs (union over runs).

Each cell: train / hold-out. Points and sets (records) are default-use records of the current data tree; the comparison applies each scheme's role of the record's group (v3) or subentry (stage 1) to the same records. Stratum = the group's stratum (A tier / energy band; the stratum's sector in parentheses when a group is drawn in another sector). Stage-1 roles exist for elm / elm_light elastic, (p,n) and sigma_tot only (stage 1 used no sigma_R or A_y).

## Totals per corpus and sector

| corpus | sector | stratum | v4 points train / hold-out (hold-out share) | v4 sets | v4 groups | v3 points train / hold-out (hold-out share) | v3 sets | v3 groups | stage1 points train / hold-out (hold-out share) | stage1 sets | stage1 groups |
|---|---|---|---|---|---|---|---|---|---|---|---|
| both | charge_exchange | **all** | 757 / 42 (5 %) | 42 / 2 | 7 / 1 | 757 / 42 (5 %) | 42 / 2 | 7 / 1 | 499 / 269 (35 %) (+31 not in stage 1) | 24 / 18 | 7 / 6 |
| both | elastic_ay | **all** | 8976 / 2221 (20 %) | 464 / 149 | 77 / 27 | 10231 / 966 (9 %) | 521 / 92 | 84 / 20 | 0 / 0 (-) (+11197 not in stage 1) | 0 / 0 | 0 / 0 |
| both | elastic_diff_xs | **all** | 51172 / 9823 (16 %) | 4591 / 669 | 216 / 75 | 52115 / 8453 (14 %) (+427 new) | 4718 / 511 | 236 / 54 | 2233 / 14293 (86 %) (+44469 not in stage 1) | 72 / 586 | 44 / 173 |
| both | neutron_total | **all** | 191708 / 75630 (28 %) | 382 / 188 | 176 / 71 | 237980 / 29358 (11 %) | 437 / 133 | 205 / 42 | 25312 / 42493 (63 %) (+199533 not in stage 1) | 18 / 150 | 16 / 89 |
| both | neutron_total_holdout | **all** | 0 / 1124 (100 %) | 0 / 9 | 0 / 6 | 0 / 1124 (100 %) | 0 / 9 | 0 / 6 | 0 / 0 (-) (+1124 not in stage 1) | 0 / 0 | 0 / 0 |
| both | proton_reaction | **all** | 403 / 47 (10 %) | 65 / 26 | 19 / 10 | 427 / 23 (5 %) | 80 / 11 | 27 / 2 | 0 / 0 (-) (+450 not in stage 1) | 0 / 0 | 0 / 0 |
| both | proton_reaction_inverse | **all** | 0 / 69 (100 %) | 0 / 39 | 0 / 12 | 0 / 69 (100 %) | 0 / 39 | 0 / 12 | 0 / 0 (-) (+69 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | charge_exchange | **all** | 572 / 42 (7 %) | 28 / 2 | 6 / 1 | 572 / 42 (7 %) | 28 / 2 | 6 / 1 | 410 / 197 (32 %) (+7 not in stage 1) | 18 / 11 | 6 / 4 |
| elm | elastic_ay | **all** | 2735 / 341 (11 %) | 93 / 15 | 32 / 8 | 2753 / 323 (11 %) | 94 / 14 | 33 / 7 | 0 / 0 (-) (+3076 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_diff_xs | **all** | 8007 / 3873 (33 %) | 286 / 294 | 65 / 26 | 7584 / 4296 (36 %) | 294 / 286 | 71 / 20 | 1231 / 5828 (83 %) (+4821 not in stage 1) | 37 / 185 | 21 / 65 |
| elm | neutron_total | **all** | 95702 / 50118 (34 %) | 203 / 94 | 92 / 39 | 138982 / 6838 (5 %) | 227 / 70 | 110 / 21 | 14939 / 980 (6 %) (+129901 not in stage 1) | 11 / 2 | 11 / 1 |
| elm | neutron_total_holdout | **all** | 0 / 1124 (100 %) | 0 / 9 | 0 / 6 | 0 / 1124 (100 %) | 0 / 9 | 0 / 6 | 0 / 0 (-) (+1124 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction | **all** | 134 / 29 (18 %) | 39 / 19 | 14 / 7 | 145 / 18 (11 %) | 49 / 9 | 19 / 2 | 0 / 0 (-) (+163 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction_inverse | **all** | 0 / 1 (100 %) | 0 / 1 | 0 / 1 | 0 / 1 (100 %) | 0 / 1 | 0 / 1 | 0 / 0 (-) (+1 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | charge_exchange | **all** | 185 / 0 (0 %) | 14 / 0 | 4 / 0 | 185 / 0 (0 %) | 14 / 0 | 4 / 0 | 89 / 72 (45 %) (+24 not in stage 1) | 6 / 7 | 4 / 2 |
| elm_light | elastic_ay | **all** | 6241 / 1880 (23 %) | 371 / 134 | 53 / 20 | 7478 / 643 (8 %) | 427 / 78 | 59 / 14 | 0 / 0 (-) (+8121 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_diff_xs | **all** | 43165 / 5950 (12 %) | 4305 / 375 | 160 / 54 | 44531 / 4157 (9 %) (+427 new) | 4424 / 225 | 174 / 39 | 1002 / 8465 (89 %) (+39648 not in stage 1) | 35 / 401 | 24 / 116 |
| elm_light | neutron_total | **all** | 96006 / 25512 (21 %) | 179 / 94 | 120 / 49 | 98998 / 22520 (19 %) | 210 / 63 | 137 / 32 | 10373 / 41513 (80 %) (+69632 not in stage 1) | 7 / 148 | 6 / 89 |
| elm_light | proton_reaction | **all** | 269 / 18 (6 %) | 26 / 7 | 16 / 7 | 282 / 5 (2 %) | 31 / 2 | 21 / 2 | 0 / 0 (-) (+287 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction_inverse | **all** | 0 / 68 (100 %) | 0 / 38 | 0 / 11 | 0 / 68 (100 %) | 0 / 38 | 0 / 11 | 0 / 0 (-) (+68 not in stage 1) | 0 / 0 | 0 / 0 |

## Per stratum

| corpus | sector | stratum | v4 points train / hold-out (hold-out share) | v4 sets | v4 groups | v3 points train / hold-out (hold-out share) | v3 sets | v3 groups | stage1 points train / hold-out (hold-out share) | stage1 sets | stage1 groups |
|---|---|---|---|---|---|---|---|---|---|---|---|
| elm | charge_exchange | Ca/>80 | 7 / 0 (0 %) | 1 / 0 | 1 / 0 | 7 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+7 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | charge_exchange | Zr-Sn/10-30 | 92 / 0 (0 %) | 5 / 0 | 1 / 0 | 92 / 0 (0 %) | 5 / 0 | 1 / 0 | 32 / 60 (65 %) | 2 / 3 | 1 / 1 |
| elm | charge_exchange | Zr-Sn/30-80 | 432 / 42 (9 %) | 17 / 2 | 2 / 1 | 432 / 42 (9 %) | 17 / 2 | 2 / 1 | 349 / 125 (26 %) | 13 / 6 | 3 / 2 |
| elm | charge_exchange | heavy/30-80 | 25 / 0 (0 %) | 4 / 0 | 1 / 0 | 25 / 0 (0 %) | 4 / 0 | 1 / 0 | 13 / 12 (48 %) | 2 / 2 | 1 / 1 |
| elm | charge_exchange | light/30-80 | 16 / 0 (0 %) | 1 / 0 | 1 / 0 | 16 / 0 (0 %) | 1 / 0 | 1 / 0 | 16 / 0 (0 %) | 1 / 0 | 1 / 0 |
| elm | elastic_ay | 12C/10-30 | 23 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 23 (100 %) | 0 / 1 | 0 / 1 | 0 / 0 (-) (+23 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | 12C/30-80 | 27 / 0 (0 %) | 2 / 0 | 1 / 0 | 27 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 0 (-) (+27 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | Ca/10-30 | 14 / 0 (0 %) | 1 / 0 | 1 / 0 | 14 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+14 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | Ca/10-30 (elastic_diff_xs) | 199 / 48 (19 %) | 9 / 3 | 2 / 1 | 199 / 48 (19 %) | 9 / 3 | 2 / 1 | 0 / 0 (-) (+247 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | Ca/30-80 | 88 / 0 (0 %) | 3 / 0 | 1 / 0 | 88 / 0 (0 %) | 3 / 0 | 1 / 0 | 0 / 0 (-) (+88 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | Ca/>80 | 24 / 19 (44 %) | 1 / 1 | 1 / 1 | 43 / 0 (0 %) | 2 / 0 | 2 / 0 | 0 / 0 (-) (+43 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | Ni-Sr/0-10 | 12 / 0 (0 %) | 1 / 0 | 1 / 0 | 12 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+12 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | Ni-Sr/10-30 | 29 / 0 (0 %) | 1 / 0 | 1 / 0 | 29 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+29 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | Zr-Sn/0-10 (elastic_diff_xs) | 114 / 0 (0 %) | 4 / 0 | 2 / 0 | 114 / 0 (0 %) | 4 / 0 | 2 / 0 | 0 / 0 (-) (+114 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | Zr-Sn/10-30 | 537 / 88 (14 %) | 19 / 4 | 3 / 2 | 559 / 66 (11 %) | 20 / 3 | 4 / 1 | 0 / 0 (-) (+625 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | Zr-Sn/10-30 (elastic_diff_xs) | 92 / 0 (0 %) | 4 / 0 | 1 / 0 | 92 / 0 (0 %) | 4 / 0 | 1 / 0 | 0 / 0 (-) (+92 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | Zr-Sn/30-80 (elastic_diff_xs) | 161 / 0 (0 %) | 5 / 0 | 2 / 0 | 161 / 0 (0 %) | 5 / 0 | 2 / 0 | 0 / 0 (-) (+161 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | Zr-Sn/>80 | 366 / 31 (8 %) | 13 / 2 | 2 / 1 | 366 / 31 (8 %) | 13 / 2 | 2 / 1 | 0 / 0 (-) (+397 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | heavy/0-10 | 202 / 49 (20 %) | 6 / 2 | 2 / 1 | 202 / 49 (20 %) | 6 / 2 | 2 / 1 | 0 / 0 (-) (+251 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | heavy/0-10 (elastic_diff_xs) | 25 / 0 (0 %) | 1 / 0 | 1 / 0 | 25 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+25 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | heavy/10-30 | 54 / 30 (36 %) | 3 / 1 | 2 / 1 | 54 / 30 (36 %) | 3 / 1 | 2 / 1 | 0 / 0 (-) (+84 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | heavy/30-80 | 354 / 76 (18 %) | 10 / 2 | 3 / 1 | 354 / 76 (18 %) | 10 / 2 | 3 / 1 | 0 / 0 (-) (+430 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | heavy/30-80 (elastic_diff_xs) | 117 / 0 (0 %) | 4 / 0 | 2 / 0 | 117 / 0 (0 %) | 4 / 0 | 2 / 0 | 0 / 0 (-) (+117 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | heavy/>80 | 184 / 0 (0 %) | 1 / 0 | 1 / 0 | 184 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+184 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | light/30-80 | 79 / 0 (0 %) | 3 / 0 | 1 / 0 | 79 / 0 (0 %) | 3 / 0 | 1 / 0 | 0 / 0 (-) (+79 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_ay | light/30-80 (elastic_diff_xs) | 34 / 0 (0 %) | 1 / 0 | 1 / 0 | 34 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+34 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_diff_xs | 12C/0-10 | 0 / 13 (100 %) | 0 / 1 | 0 / 1 | 0 / 13 (100 %) | 0 / 1 | 0 / 1 | 0 / 0 (-) (+13 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_diff_xs | 12C/>80 | 29 / 0 (0 %) | 2 / 0 | 1 / 0 | 29 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 0 (-) (+29 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_diff_xs | Ca/0-10 | 289 / 57 (16 %) | 19 / 4 | 2 / 3 | 340 / 6 (2 %) | 22 / 1 | 4 / 1 | 18 / 48 (73 %) (+280 not in stage 1) | 1 / 3 | 1 / 3 |
| elm | elastic_diff_xs | Ca/10-30 | 565 / 139 (20 %) | 19 / 7 | 4 / 2 | 565 / 139 (20 %) | 19 / 7 | 4 / 2 | 132 / 572 (81 %) | 5 / 21 | 4 / 6 |
| elm | elastic_diff_xs | Ca/30-80 | 945 / 232 (20 %) | 19 / 3 | 2 / 1 | 94 / 1083 (92 %) | 2 / 20 | 1 / 2 | 192 / 985 (84 %) | 4 / 18 | 1 / 3 |
| elm | elastic_diff_xs | Ca/>80 | 127 / 11 (8 %) | 16 / 1 | 1 / 1 | 138 / 0 (0 %) | 17 / 0 | 2 / 0 | 24 / 40 (62 %) (+74 not in stage 1) | 3 / 5 | 1 / 1 |
| elm | elastic_diff_xs | Ni-Sr/0-10 | 86 / 33 (28 %) | 7 / 3 | 3 / 1 | 119 / 0 (0 %) | 10 / 0 | 4 / 0 | 0 / 83 (100 %) (+36 not in stage 1) | 0 / 6 | 0 / 3 |
| elm | elastic_diff_xs | Ni-Sr/10-30 | 59 / 0 (0 %) | 2 / 0 | 2 / 0 | 59 / 0 (0 %) | 2 / 0 | 2 / 0 | 0 / 59 (100 %) | 0 / 2 | 0 / 2 |
| elm | elastic_diff_xs | Ni-Sr/10-30 (elastic_ay) | 27 / 0 (0 %) | 1 / 0 | 1 / 0 | 27 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 27 (100 %) | 0 / 1 | 0 / 1 |
| elm | elastic_diff_xs | Zr-Sn/0-10 | 1388 / 2381 (63 %) | 72 / 241 | 12 / 4 | 1559 / 2210 (59 %) | 85 / 228 | 13 / 3 | 0 / 383 (100 %) (+3386 not in stage 1) | 0 / 21 | 0 / 7 |
| elm | elastic_diff_xs | Zr-Sn/10-30 | 1030 / 430 (29 %) | 39 / 14 | 10 / 3 | 1123 / 337 (23 %) | 42 / 11 | 11 / 2 | 245 / 1215 (83 %) | 8 / 45 | 5 / 13 |
| elm | elastic_diff_xs | Zr-Sn/10-30 (elastic_ay) | 210 / 0 (0 %) | 7 / 0 | 1 / 0 | 210 / 0 (0 %) | 7 / 0 | 1 / 0 | 60 / 150 (71 %) | 2 / 5 | 1 / 1 |
| elm | elastic_diff_xs | Zr-Sn/30-80 | 673 / 60 (8 %) | 18 / 3 | 3 / 1 | 673 / 60 (8 %) | 18 / 3 | 3 / 1 | 152 / 581 (79 %) | 4 / 17 | 2 / 4 |
| elm | elastic_diff_xs | Zr-Sn/>80 | 13 / 0 (0 %) | 1 / 0 | 1 / 0 | 13 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+13 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_diff_xs | Zr-Sn/>80 (elastic_ay) | 92 / 31 (25 %) | 4 / 2 | 2 / 1 | 92 / 31 (25 %) | 4 / 2 | 2 / 1 | 0 / 0 (-) (+123 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | elastic_diff_xs | heavy/0-10 | 519 / 58 (10 %) | 18 / 3 | 7 / 1 | 491 / 86 (15 %) | 16 / 5 | 5 / 3 | 0 / 256 (100 %) (+321 not in stage 1) | 0 / 8 | 0 / 4 |
| elm | elastic_diff_xs | heavy/0-10 (elastic_ay) | 32 / 0 (0 %) | 1 / 0 | 1 / 0 | 32 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 32 (100 %) | 0 / 1 | 0 / 1 |
| elm | elastic_diff_xs | heavy/10-30 | 250 / 82 (25 %) | 8 / 3 | 2 / 2 | 332 / 0 (0 %) | 11 / 0 | 4 / 0 | 54 / 278 (84 %) | 2 / 9 | 1 / 4 |
| elm | elastic_diff_xs | heavy/10-30 (elastic_ay) | 13 / 0 (0 %) | 1 / 0 | 1 / 0 | 13 / 0 (0 %) | 1 / 0 | 1 / 0 | 13 / 0 (0 %) | 1 / 0 | 1 / 0 |
| elm | elastic_diff_xs | heavy/30-80 | 698 / 95 (12 %) | 12 / 3 | 3 / 2 | 725 / 68 (9 %) | 13 / 2 | 4 / 1 | 154 / 621 (80 %) (+18 not in stage 1) | 3 / 11 | 2 / 5 |
| elm | elastic_diff_xs | heavy/30-80 (elastic_ay) | 85 / 0 (0 %) | 2 / 0 | 1 / 0 | 85 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 85 (100 %) | 0 / 2 | 0 / 1 |
| elm | elastic_diff_xs | heavy/>80 | 692 / 30 (4 %) | 13 / 1 | 2 / 1 | 722 / 0 (0 %) | 14 / 0 | 3 / 0 | 164 / 30 (15 %) (+528 not in stage 1) | 3 / 1 | 1 / 1 |
| elm | elastic_diff_xs | light/10-30 | 0 / 221 (100 %) | 0 / 5 | 0 / 2 | 0 / 221 (100 %) | 0 / 5 | 0 / 2 | 0 / 221 (100 %) | 0 / 5 | 0 / 2 |
| elm | elastic_diff_xs | light/30-80 | 106 / 0 (0 %) | 2 / 0 | 2 / 0 | 64 / 42 (40 %) | 1 / 1 | 1 / 1 | 0 / 106 (100 %) | 0 / 2 | 0 / 2 |
| elm | elastic_diff_xs | light/30-80 (elastic_ay) | 79 / 0 (0 %) | 3 / 0 | 1 / 0 | 79 / 0 (0 %) | 3 / 0 | 1 / 0 | 23 / 56 (71 %) | 1 / 2 | 1 / 1 |
| elm | neutron_total | 12C/0-10 | 1274 / 0 (0 %) | 3 / 0 | 3 / 0 | 1274 / 0 (0 %) | 3 / 0 | 3 / 0 | 0 / 0 (-) (+1274 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | 12C/10-30 | 2 / 0 (0 %) | 2 / 0 | 1 / 0 | 2 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 0 (-) (+2 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | 12C/10-30 (elastic_diff_xs) | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+1 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | 12C/30-80 | 4 / 0 (0 %) | 1 / 0 | 1 / 0 | 4 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+4 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | Ca/0-10 | 4283 / 1346 (24 %) | 9 / 6 | 7 / 3 | 4570 / 1059 (19 %) | 11 / 4 | 9 / 1 | 1401 / 0 (0 %) (+4228 not in stage 1) | 1 / 0 | 1 / 0 |
| elm | neutron_total | Ca/0-10 (elastic_diff_xs) | 0 / 1 (100 %) | 0 / 1 | 0 / 1 | 0 / 1 (100 %) | 0 / 1 | 0 / 1 | 0 / 0 (-) (+1 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | Ca/10-30 | 17 / 1 (6 %) | 1 / 1 | 1 / 1 | 18 / 0 (0 %) | 2 / 0 | 2 / 0 | 0 / 0 (-) (+18 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | Ca/30-80 | 3 / 0 (0 %) | 1 / 0 | 1 / 0 | 3 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+3 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | Ca/>80 | 542 / 0 (0 %) | 3 / 0 | 2 / 0 | 542 / 0 (0 %) | 3 / 0 | 2 / 0 | 473 / 0 (0 %) (+69 not in stage 1) | 2 / 0 | 2 / 0 |
| elm | neutron_total | Ni-Sr/0-10 | 11615 / 155 (1 %) | 4 / 7 | 3 / 5 | 11764 / 6 (0 %) | 10 / 1 | 7 / 1 | 0 / 0 (-) (+11770 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | Ni-Sr/10-30 | 11 / 0 (0 %) | 1 / 0 | 1 / 0 | 11 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+11 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | Ni-Sr/>80 | 2 / 0 (0 %) | 2 / 0 | 1 / 0 | 2 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 0 (-) (+2 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | Zr-Sn/0-10 | 44583 / 39225 (47 %) | 59 / 9 | 15 / 5 | 83800 / 8 (0 %) | 67 / 1 | 19 / 1 | 2481 / 980 (28 %) (+80347 not in stage 1) | 3 / 2 | 3 / 1 |
| elm | neutron_total | Zr-Sn/0-10 (elastic_diff_xs) | 258 / 532 (67 %) | 2 / 6 | 1 / 2 | 258 / 532 (67 %) | 2 / 6 | 1 / 2 | 129 / 0 (0 %) (+661 not in stage 1) | 1 / 0 | 1 / 0 |
| elm | neutron_total | Zr-Sn/10-30 | 82 / 27 (25 %) | 30 / 6 | 6 / 1 | 82 / 27 (25 %) | 30 / 6 | 6 / 1 | 0 / 0 (-) (+109 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | Zr-Sn/10-30 (elastic_diff_xs) | 263 / 0 (0 %) | 5 / 0 | 1 / 0 | 263 / 0 (0 %) | 5 / 0 | 1 / 0 | 0 / 0 (-) (+263 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | Zr-Sn/>80 | 404 / 404 (50 %) | 1 / 1 | 1 / 1 | 404 / 404 (50 %) | 1 / 1 | 1 / 1 | 404 / 0 (0 %) (+404 not in stage 1) | 1 / 0 | 1 / 0 |
| elm | neutron_total | heavy/0-10 | 28244 / 6639 (19 %) | 22 / 22 | 19 / 7 | 31881 / 3002 (9 %) | 30 / 14 | 24 / 2 | 9647 / 0 (0 %) (+25236 not in stage 1) | 2 / 0 | 2 / 0 |
| elm | neutron_total | heavy/0-10 (elastic_ay) | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+1 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | heavy/0-10 (elastic_diff_xs) | 0 / 50 (100 %) | 0 / 1 | 0 / 1 | 0 / 50 (100 %) | 0 / 1 | 0 / 1 | 0 / 0 (-) (+50 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | heavy/10-30 | 142 / 84 (37 %) | 22 / 3 | 11 / 2 | 116 / 110 (49 %) | 17 / 8 | 10 / 3 | 0 / 0 (-) (+226 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | heavy/30-80 | 14 / 0 (0 %) | 1 / 0 | 1 / 0 | 14 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+14 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | heavy/>80 | 425 / 17 (4 %) | 7 / 6 | 5 / 4 | 437 / 5 (1 %) | 8 / 5 | 6 / 3 | 404 / 0 (0 %) (+38 not in stage 1) | 1 / 0 | 1 / 0 |
| elm | neutron_total | heavy/>80 (neutron_total_holdout) | 0 / 1616 (100 %) | 0 / 4 | 0 / 1 | 0 / 1616 (100 %) | 0 / 4 | 0 / 1 | 0 / 0 (-) (+1616 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | light/0-10 | 3507 / 3 (0 %) | 16 / 3 | 4 / 1 | 3507 / 3 (0 %) | 16 / 3 | 4 / 1 | 0 / 0 (-) (+3510 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | light/10-30 | 23 / 9 (28 %) | 8 / 9 | 4 / 2 | 24 / 8 (25 %) | 9 / 8 | 5 / 1 | 0 / 0 (-) (+32 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | light/30-80 | 2 / 7 (78 %) | 1 / 7 | 1 / 1 | 2 / 7 (78 %) | 1 / 7 | 1 / 1 | 0 / 0 (-) (+9 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total | light/>80 | 0 / 2 (100 %) | 0 / 2 | 0 / 1 | 2 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 0 (-) (+2 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total_holdout | heavy/0-10 (neutron_total) | 0 / 69 (100 %) | 0 / 2 | 0 / 1 | 0 / 69 (100 %) | 0 / 2 | 0 / 1 | 0 / 0 (-) (+69 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total_holdout | heavy/10-30 | 0 / 311 (100 %) | 0 / 4 | 0 / 3 | 0 / 311 (100 %) | 0 / 4 | 0 / 3 | 0 / 0 (-) (+311 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total_holdout | heavy/10-30 (neutron_total) | 0 / 64 (100 %) | 0 / 1 | 0 / 1 | 0 / 64 (100 %) | 0 / 1 | 0 / 1 | 0 / 0 (-) (+64 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | neutron_total_holdout | heavy/>80 | 0 / 680 (100 %) | 0 / 2 | 0 / 1 | 0 / 680 (100 %) | 0 / 2 | 0 / 1 | 0 / 0 (-) (+680 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction | 12C/>80 | 2 / 0 (0 %) | 2 / 0 | 1 / 0 | 2 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 0 (-) (+2 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction | Ca/10-30 | 17 / 0 (0 %) | 1 / 0 | 1 / 0 | 17 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+17 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction | Ca/30-80 | 7 / 0 (0 %) | 1 / 0 | 1 / 0 | 7 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+7 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction | Ca/>80 | 18 / 1 (5 %) | 3 / 1 | 1 / 1 | 19 / 0 (0 %) | 4 / 0 | 2 / 0 | 0 / 0 (-) (+19 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction | Ni-Sr/10-30 | 7 / 3 (30 %) | 4 / 2 | 3 / 2 | 10 / 0 (0 %) | 6 / 0 | 5 / 0 | 0 / 0 (-) (+10 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction | Zr-Sn/0-10 | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+1 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction | Zr-Sn/10-30 | 8 / 6 (43 %) | 5 / 6 | 1 / 1 | 14 / 0 (0 %) | 11 / 0 | 2 / 0 | 0 / 0 (-) (+14 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction | Zr-Sn/30-80 | 49 / 18 (27 %) | 13 / 9 | 2 / 2 | 49 / 18 (27 %) | 13 / 9 | 2 / 2 | 0 / 0 (-) (+67 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction | Zr-Sn/>80 | 6 / 0 (0 %) | 6 / 0 | 1 / 0 | 6 / 0 (0 %) | 6 / 0 | 1 / 0 | 0 / 0 (-) (+6 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction | heavy/>80 | 4 / 1 (20 %) | 1 / 1 | 1 / 1 | 5 / 0 (0 %) | 2 / 0 | 2 / 0 | 0 / 0 (-) (+5 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction | light/30-80 | 15 / 0 (0 %) | 2 / 0 | 1 / 0 | 15 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 0 (-) (+15 not in stage 1) | 0 / 0 | 0 / 0 |
| elm | proton_reaction_inverse | heavy/>80 | 0 / 1 (100 %) | 0 / 1 | 0 / 1 | 0 / 1 (100 %) | 0 / 1 | 0 / 1 | 0 / 0 (-) (+1 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | charge_exchange | Zr-Sn/10-30 | 35 / 0 (0 %) | 2 / 0 | 1 / 0 | 35 / 0 (0 %) | 2 / 0 | 1 / 0 | 35 / 0 (0 %) | 2 / 0 | 1 / 0 |
| elm_light | charge_exchange | Zr-Sn/30-80 | 16 / 0 (0 %) | 1 / 0 | 1 / 0 | 16 / 0 (0 %) | 1 / 0 | 1 / 0 | 16 / 0 (0 %) | 1 / 0 | 1 / 0 |
| elm_light | charge_exchange | light/10-30 | 69 / 0 (0 %) | 7 / 0 | 1 / 0 | 69 / 0 (0 %) | 7 / 0 | 1 / 0 | 10 / 59 (86 %) | 1 / 6 | 1 / 1 |
| elm_light | charge_exchange | light/30-80 | 65 / 0 (0 %) | 4 / 0 | 1 / 0 | 65 / 0 (0 %) | 4 / 0 | 1 / 0 | 28 / 13 (32 %) (+24 not in stage 1) | 2 / 1 | 1 / 1 |
| elm_light | elastic_ay | 12C/0-10 | 580 / 307 (35 %) | 71 / 50 | 5 / 3 | 515 / 372 (42 %) | 62 / 59 | 3 / 5 | 0 / 0 (-) (+887 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | 12C/0-10 (elastic_diff_xs) | 1133 / 0 (0 %) | 37 / 0 | 4 / 0 | 1133 / 0 (0 %) | 37 / 0 | 4 / 0 | 0 / 0 (-) (+1133 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | 12C/10-30 | 463 / 69 (13 %) | 33 / 7 | 8 / 1 | 418 / 114 (21 %) | 31 / 9 | 7 / 2 | 0 / 0 (-) (+532 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | 12C/30-80 | 249 / 77 (24 %) | 9 / 4 | 5 / 2 | 249 / 77 (24 %) | 9 / 4 | 5 / 2 | 0 / 0 (-) (+326 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | 12C/30-80 (elastic_diff_xs) | 458 / 0 (0 %) | 18 / 0 | 1 / 0 | 458 / 0 (0 %) | 18 / 0 | 1 / 0 | 0 / 0 (-) (+458 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | 12C/>80 | 20 / 9 (31 %) | 1 / 1 | 1 / 1 | 29 / 0 (0 %) | 2 / 0 | 2 / 0 | 0 / 0 (-) (+29 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | 12C/>80 (elastic_diff_xs) | 157 / 12 (7 %) | 4 / 1 | 3 / 1 | 169 / 0 (0 %) | 5 / 0 | 4 / 0 | 0 / 0 (-) (+169 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | Ca/10-30 | 29 / 0 (0 %) | 2 / 0 | 1 / 0 | 29 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 0 (-) (+29 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | Ca/30-80 | 71 / 0 (0 %) | 3 / 0 | 1 / 0 | 71 / 0 (0 %) | 3 / 0 | 1 / 0 | 0 / 0 (-) (+71 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | Ca/>80 | 36 / 18 (33 %) | 2 / 2 | 1 / 1 | 54 / 0 (0 %) | 4 / 0 | 2 / 0 | 0 / 0 (-) (+54 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | Zr-Sn/0-10 (elastic_diff_xs) | 17 / 0 (0 %) | 1 / 0 | 1 / 0 | 17 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+17 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | Zr-Sn/>80 | 17 / 0 (0 %) | 1 / 0 | 1 / 0 | 17 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+17 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | light/0-10 | 1943 / 1079 (36 %) | 148 / 55 | 8 / 3 | 2990 / 32 (1 %) | 200 / 3 | 9 / 2 | 0 / 0 (-) (+3022 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | light/0-10 (elastic_diff_xs) | 0 / 10 (100 %) | 0 / 1 | 0 / 1 | 10 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+10 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | light/10-30 | 218 / 171 (44 %) | 12 / 7 | 4 / 2 | 369 / 20 (5 %) | 18 / 1 | 5 / 1 | 0 / 0 (-) (+389 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | light/10-30 (elastic_diff_xs) | 160 / 0 (0 %) | 9 / 0 | 2 / 0 | 160 / 0 (0 %) | 9 / 0 | 2 / 0 | 0 / 0 (-) (+160 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | light/30-80 | 393 / 69 (15 %) | 11 / 3 | 2 / 2 | 462 / 0 (0 %) | 14 / 0 | 4 / 0 | 0 / 0 (-) (+462 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | light/30-80 (elastic_diff_xs) | 95 / 0 (0 %) | 3 / 0 | 2 / 0 | 95 / 0 (0 %) | 3 / 0 | 2 / 0 | 0 / 0 (-) (+95 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | light/>80 | 78 / 38 (33 %) | 2 / 2 | 2 / 2 | 109 / 7 (6 %) | 3 / 1 | 3 / 1 | 0 / 0 (-) (+116 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_ay | light/>80 (elastic_diff_xs) | 124 / 21 (14 %) | 4 / 1 | 1 / 1 | 124 / 21 (14 %) | 4 / 1 | 1 / 1 | 0 / 0 (-) (+145 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_diff_xs | 12C/0-10 | 9067 / 1061 (10 %) | 761 / 67 | 25 / 7 | 8640 / 1061 (11 %) (+427 new) | 730 / 67 | 24 / 7 | 0 / 142 (100 %) (+9986 not in stage 1) | 0 / 7 | 0 / 4 |
| elm_light | elastic_diff_xs | 12C/0-10 (elastic_ay) | 14 / 243 (95 %) | 2 / 39 | 1 / 1 | 0 / 257 (100 %) | 0 / 41 | 0 / 2 | 0 / 0 (-) (+257 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_diff_xs | 12C/10-30 | 2119 / 573 (21 %) | 112 / 29 | 28 / 10 | 2161 / 531 (20 %) | 116 / 25 | 29 / 9 | 93 / 2026 (96 %) (+573 not in stage 1) | 4 / 112 | 3 / 34 |
| elm_light | elastic_diff_xs | 12C/10-30 (elastic_ay) | 0 / 68 (100 %) | 0 / 7 | 0 / 1 | 0 / 68 (100 %) | 0 / 7 | 0 / 1 | 0 / 0 (-) (+68 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_diff_xs | 12C/30-80 | 674 / 81 (11 %) | 24 / 1 | 4 / 1 | 674 / 81 (11 %) | 24 / 1 | 4 / 1 | 27 / 728 (96 %) | 1 / 24 | 1 / 5 |
| elm_light | elastic_diff_xs | 12C/30-80 (elastic_ay) | 58 / 0 (0 %) | 2 / 0 | 2 / 0 | 58 / 0 (0 %) | 2 / 0 | 2 / 0 | 32 / 26 (45 %) | 1 / 1 | 1 / 1 |
| elm_light | elastic_diff_xs | 12C/>80 | 228 / 80 (26 %) | 7 / 5 | 5 / 4 | 274 / 34 (11 %) | 11 / 1 | 8 / 1 | 0 / 0 (-) (+308 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_diff_xs | Ca/10-30 | 45 / 0 (0 %) | 2 / 0 | 1 / 0 | 45 / 0 (0 %) | 2 / 0 | 1 / 0 | 45 / 0 (0 %) | 2 / 0 | 1 / 0 |
| elm_light | elastic_diff_xs | Ca/30-80 | 394 / 84 (18 %) | 7 / 2 | 1 / 1 | 394 / 84 (18 %) | 7 / 2 | 1 / 1 | 114 / 364 (76 %) | 2 / 7 | 1 / 2 |
| elm_light | elastic_diff_xs | Ni-Sr/0-10 | 0 / 11 (100 %) | 0 / 1 | 0 / 1 | 11 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+11 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_diff_xs | Zr-Sn/0-10 | 17 / 0 (0 %) | 1 / 0 | 1 / 0 | 17 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+17 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_diff_xs | Zr-Sn/10-30 | 29 / 0 (0 %) | 1 / 0 | 1 / 0 | 29 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 29 (100 %) | 0 / 1 | 0 / 1 |
| elm_light | elastic_diff_xs | Zr-Sn/10-30 (neutron_total) | 8 / 0 (0 %) | 1 / 0 | 1 / 0 | 8 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+8 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_diff_xs | Zr-Sn/30-80 | 38 / 0 (0 %) | 1 / 0 | 1 / 0 | 38 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 38 (100 %) | 0 / 1 | 0 / 1 |
| elm_light | elastic_diff_xs | Zr-Sn/>80 (elastic_ay) | 17 / 0 (0 %) | 1 / 0 | 1 / 0 | 17 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+17 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_diff_xs | heavy/30-80 | 63 / 0 (0 %) | 1 / 0 | 1 / 0 | 63 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 63 (100 %) | 0 / 1 | 0 / 1 |
| elm_light | elastic_diff_xs | light/0-10 | 25470 / 1333 (5 %) | 3123 / 122 | 38 / 14 | 26212 / 591 (2 %) | 3218 / 27 | 48 / 4 | 0 / 1566 (100 %) (+25237 not in stage 1) | 0 / 100 | 0 / 21 |
| elm_light | elastic_diff_xs | light/0-10 (elastic_ay) | 1545 / 1043 (40 %) | 112 / 52 | 3 / 1 | 2588 / 0 (0 %) | 164 / 0 | 4 / 0 | 0 / 0 (-) (+2588 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | elastic_diff_xs | light/10-30 | 2346 / 674 (22 %) | 116 / 36 | 33 / 7 | 2267 / 753 (25 %) | 111 / 41 | 32 / 8 | 363 / 2388 (87 %) (+269 not in stage 1) | 15 / 122 | 11 / 36 |
| elm_light | elastic_diff_xs | light/30-80 | 648 / 611 (49 %) | 18 / 10 | 8 / 2 | 604 / 655 (52 %) | 17 / 11 | 7 / 3 | 204 / 1010 (83 %) (+45 not in stage 1) | 5 / 22 | 4 / 8 |
| elm_light | elastic_diff_xs | light/30-80 (elastic_ay) | 135 / 15 (10 %) | 5 / 1 | 1 / 1 | 150 / 0 (0 %) | 6 / 0 | 2 / 0 | 124 / 26 (17 %) | 5 / 1 | 2 / 1 |
| elm_light | elastic_diff_xs | light/>80 | 172 / 35 (17 %) | 6 / 1 | 2 / 1 | 172 / 35 (17 %) | 6 / 1 | 2 / 1 | 0 / 59 (100 %) (+148 not in stage 1) | 0 / 2 | 0 / 1 |
| elm_light | elastic_diff_xs | light/>80 (elastic_ay) | 78 / 38 (33 %) | 2 / 2 | 2 / 2 | 109 / 7 (6 %) | 3 / 1 | 3 / 1 | 0 / 0 (-) (+116 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | neutron_total | 12C/0-10 | 65277 / 5164 (7 %) | 47 / 12 | 36 / 9 | 65277 / 5164 (7 %) | 47 / 12 | 36 / 9 | 0 / 26880 (100 %) (+43561 not in stage 1) | 0 / 19 | 0 / 14 |
| elm_light | neutron_total | 12C/0-10 (elastic_diff_xs) | 60 / 0 (0 %) | 3 / 0 | 3 / 0 | 60 / 0 (0 %) | 3 / 0 | 3 / 0 | 0 / 2 (100 %) (+58 not in stage 1) | 0 / 1 | 0 / 1 |
| elm_light | neutron_total | 12C/10-30 | 138 / 58 (30 %) | 12 / 8 | 9 / 3 | 194 / 2 (1 %) | 18 / 2 | 11 / 1 | 0 / 195 (100 %) (+1 not in stage 1) | 0 / 19 | 0 / 11 |
| elm_light | neutron_total | 12C/10-30 (elastic_diff_xs) | 2 / 0 (0 %) | 2 / 0 | 2 / 0 | 2 / 0 (0 %) | 2 / 0 | 2 / 0 | 0 / 1 (100 %) (+1 not in stage 1) | 0 / 1 | 0 / 1 |
| elm_light | neutron_total | 12C/30-80 | 38 / 17 (31 %) | 2 / 3 | 2 / 1 | 55 / 0 (0 %) | 5 / 0 | 3 / 0 | 0 / 44 (100 %) (+11 not in stage 1) | 0 / 4 | 0 / 2 |
| elm_light | neutron_total | 12C/>80 | 411 / 29 (7 %) | 2 / 3 | 2 / 2 | 440 / 0 (0 %) | 5 / 0 | 4 / 0 | 0 / 425 (100 %) (+15 not in stage 1) | 0 / 4 | 0 / 3 |
| elm_light | neutron_total | Ca/0-10 | 346 / 0 (0 %) | 1 / 0 | 1 / 0 | 346 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+346 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | neutron_total | Ca/10-30 | 0 / 1 (100 %) | 0 / 1 | 0 / 1 | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 1 (100 %) | 0 / 1 | 0 / 1 |
| elm_light | neutron_total | Ca/30-80 | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 1 (100 %) | 0 / 1 | 0 / 1 |
| elm_light | neutron_total | Ca/>80 | 42 / 0 (0 %) | 1 / 0 | 1 / 0 | 42 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 42 (100 %) | 0 / 1 | 0 / 1 |
| elm_light | neutron_total | Ni-Sr/0-10 | 0 / 1 (100 %) | 0 / 1 | 0 / 1 | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+1 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | neutron_total | Ni-Sr/>80 | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+1 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | neutron_total | Zr-Sn/0-10 | 2003 / 14 (1 %) | 8 / 1 | 4 / 1 | 2017 / 0 (0 %) | 9 / 0 | 5 / 0 | 738 / 1234 (63 %) (+45 not in stage 1) | 2 / 5 | 1 / 3 |
| elm_light | neutron_total | Zr-Sn/10-30 | 18 / 17 (49 %) | 6 / 4 | 3 / 1 | 18 / 17 (49 %) | 6 / 4 | 3 / 1 | 0 / 22 (100 %) (+13 not in stage 1) | 0 / 6 | 0 / 3 |
| elm_light | neutron_total | heavy/0-10 | 104 / 1024 (91 %) | 2 / 6 | 2 / 2 | 104 / 1024 (91 %) | 2 / 6 | 2 / 2 | 0 / 740 (100 %) (+388 not in stage 1) | 0 / 4 | 0 / 1 |
| elm_light | neutron_total | heavy/10-30 | 15 / 102 (87 %) | 8 / 3 | 5 / 2 | 15 / 102 (87 %) | 8 / 3 | 5 / 2 | 0 / 95 (100 %) (+22 not in stage 1) | 0 / 8 | 0 / 7 |
| elm_light | neutron_total | heavy/30-80 | 11 / 0 (0 %) | 1 / 0 | 1 / 0 | 11 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 11 (100 %) | 0 / 1 | 0 / 1 |
| elm_light | neutron_total | heavy/>80 | 21 / 24 (53 %) | 5 / 7 | 3 / 3 | 41 / 4 (9 %) | 8 / 4 | 4 / 2 | 0 / 22 (100 %) (+23 not in stage 1) | 0 / 5 | 0 / 2 |
| elm_light | neutron_total | heavy/>80 (neutron_total_holdout) | 0 / 1212 (100 %) | 0 / 3 | 0 / 1 | 0 / 1212 (100 %) | 0 / 3 | 0 / 1 | 404 / 404 (50 %) (+404 not in stage 1) | 1 / 1 | 1 / 1 |
| elm_light | neutron_total | light/0-10 | 26590 / 17812 (40 %) | 48 / 18 | 32 / 12 | 29427 / 14975 (34 %) | 53 / 13 | 35 / 9 | 8827 / 10906 (55 %) (+24669 not in stage 1) | 3 / 29 | 3 / 18 |
| elm_light | neutron_total | light/0-10 (elastic_diff_xs) | 0 / 6 (100 %) | 0 / 1 | 0 / 1 | 6 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 6 (100 %) | 0 / 1 | 0 / 1 |
| elm_light | neutron_total | light/10-30 | 87 / 19 (18 %) | 20 / 15 | 8 / 6 | 90 / 16 (15 %) | 23 / 12 | 10 / 4 | 0 / 45 (100 %) (+61 not in stage 1) | 0 / 25 | 0 / 12 |
| elm_light | neutron_total | light/30-80 | 33 / 4 (11 %) | 7 / 4 | 2 / 1 | 33 / 4 (11 %) | 7 / 4 | 2 / 1 | 0 / 31 (100 %) (+6 not in stage 1) | 0 / 9 | 0 / 3 |
| elm_light | neutron_total | light/>80 | 808 / 8 (1 %) | 2 / 4 | 2 / 2 | 816 / 0 (0 %) | 6 / 0 | 4 / 0 | 404 / 406 (50 %) (+6 not in stage 1) | 1 / 3 | 1 / 2 |
| elm_light | proton_reaction | 12C/10-30 | 10 / 4 (29 %) | 1 / 2 | 1 / 2 | 14 / 0 (0 %) | 3 / 0 | 3 / 0 | 0 / 0 (-) (+14 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | 12C/30-80 | 23 / 0 (0 %) | 2 / 0 | 1 / 0 | 23 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 0 (-) (+23 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | 12C/>80 | 2 / 0 (0 %) | 1 / 0 | 1 / 0 | 2 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+2 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | Ca/10-30 | 10 / 0 (0 %) | 1 / 0 | 1 / 0 | 10 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+10 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | Ca/30-80 | 10 / 0 (0 %) | 2 / 0 | 1 / 0 | 10 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 0 (-) (+10 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | Ca/>80 | 6 / 1 (14 %) | 1 / 1 | 1 / 1 | 7 / 0 (0 %) | 2 / 0 | 2 / 0 | 0 / 0 (-) (+7 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | Ni-Sr/10-30 | 3 / 0 (0 %) | 3 / 0 | 2 / 0 | 3 / 0 (0 %) | 3 / 0 | 2 / 0 | 0 / 0 (-) (+3 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | Zr-Sn/0-10 | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 1 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+1 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | Zr-Sn/10-30 | 2 / 0 (0 %) | 1 / 0 | 1 / 0 | 2 / 0 (0 %) | 1 / 0 | 1 / 0 | 0 / 0 (-) (+2 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | Zr-Sn/30-80 | 3 / 5 (62 %) | 3 / 2 | 1 / 2 | 3 / 5 (62 %) | 3 / 2 | 1 / 2 | 0 / 0 (-) (+8 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | Zr-Sn/>80 | 2 / 0 (0 %) | 2 / 0 | 1 / 0 | 2 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 0 (-) (+2 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | heavy/>80 | 4 / 1 (20 %) | 1 / 1 | 1 / 1 | 5 / 0 (0 %) | 2 / 0 | 2 / 0 | 0 / 0 (-) (+5 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | light/30-80 | 191 / 7 (4 %) | 5 / 1 | 2 / 1 | 198 / 0 (0 %) | 6 / 0 | 3 / 0 | 0 / 0 (-) (+198 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction | light/>80 (elastic_diff_xs) | 2 / 0 (0 %) | 2 / 0 | 1 / 0 | 2 / 0 (0 %) | 2 / 0 | 1 / 0 | 0 / 0 (-) (+2 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction_inverse | light/30-80 | 0 / 62 (100 %) | 0 / 34 | 0 / 9 | 0 / 62 (100 %) | 0 / 34 | 0 / 9 | 0 / 0 (-) (+62 not in stage 1) | 0 / 0 | 0 / 0 |
| elm_light | proton_reaction_inverse | light/>80 | 0 / 6 (100 %) | 0 / 4 | 0 / 2 | 0 / 6 (100 %) | 0 / 4 | 0 / 2 | 0 / 0 (-) (+6 not in stage 1) | 0 / 0 | 0 / 0 |

## Records whose role changed from v3 to v4

| corpus | sector | change | records |
|---|---|---|---|
| elm | elastic_ay | holdout -> train | 1 |
| elm | elastic_ay | train -> holdout | 2 |
| elm | elastic_diff_xs | holdout -> train | 20 |
| elm | elastic_diff_xs | train -> holdout | 28 |
| elm | neutron_total | holdout -> train | 5 |
| elm | neutron_total | train -> holdout | 29 |
| elm | proton_reaction | train -> holdout | 10 |
| elm_light | elastic_ay | holdout -> train | 11 |
| elm_light | elastic_ay | train -> holdout | 67 |
| elm_light | elastic_diff_xs | holdout -> train | 8 |
| elm_light | elastic_diff_xs | train -> holdout | 158 |
| elm_light | neutron_total | train -> holdout | 31 |
| elm_light | proton_reaction | train -> holdout | 5 |
