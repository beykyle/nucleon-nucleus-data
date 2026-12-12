# Author-uncertainty corrections: per-record changes

Generated (until 12-11) by the since removed `scripts/apply_author_errors.py`: every record the corrections of
[AUTHOR_UNCERTAINTIES.md](AUTHOR_UNCERTAINTIES.md) change or drop, in

- **elm**, compared with the record as curated from EXFOR without them (git revision `8d2e300`); sm3 takes most of its records from ELM, so the same changes reach it;
- **kduq_evaluated**, **chuq_evaluated**, **test_evaluated**, compared with the same record in the static corpus (kduq, chuq, test) it is derived from.

Columns:
- *change*: `table` = values and errors replaced by the authors' tabulation; `errors` = per-point uncertainties
  and/or normalisation changed; **dropped** = the record is removed.
- *median error*: relative (%) for cross sections, absolute for analysing powers (Ay).
- *norm*: the fractional normalisation uncertainty (`systematic_normalization_error`), where it changed.

Totals: 278 records changed, 57 dropped, 1393 unchanged.

| corpus | sector | target | subentry | E (MeV) | change | points | median error before → after | norm |
|---|---|---|---|---|---|---|---|---|
| elm | charge_exchange | Ca-48 | O0178008 | 25 | table | 36 → 32 | 7.0 % → 3.8 % | 10.0 → 11.2 % |
| elm | charge_exchange | Ca-48 | O0178007 | 35 | table | 33 → 32 | 7.0 % → 10.1 % | 10.0 → 11.2 % |
| elm | charge_exchange | Ca-48 | O0178006 | 45 | table | 25 → 25 | 21.2 % → 19.8 % | 10.0 → 11.2 % |
| elm | charge_exchange | Ca-48 | C0134004 | 160 | errors | 7 → 7 | 3.7 % → 3.7 % |  |
| elm | charge_exchange | Pb-208 | O0178017 | 25 | table | 31 → 32 | 7.0 % → 9.7 % | 10.0 → 11.2 % |
| elm | charge_exchange | Pb-208 | O0178016 | 35 | table | 32 → 32 | 7.0 % → 13.0 % | 10.0 → 11.2 % |
| elm | charge_exchange | Pb-208 | O0178015 | 45 | table | 35 → 32 | 18.4 % → 15.3 % | 10.0 → 11.2 % |
| elm | charge_exchange | Sn-116 | E2092018 | 35 | errors | 11 → 11 | 3.2 % → 3.2 % |  |
| elm | charge_exchange | Sn-116 | O0138003 | 35.3 | errors | 20 → 20 | 6.8 % → 6.8 % |  |
| elm | charge_exchange | Sn-120 | O0178014 | 25 | table | 33 → 32 | 7.0 % → 7.2 % | 10.0 → 11.2 % |
| elm | charge_exchange | Sn-120 | E2092019 | 35 | errors | 5 → 5 | 1.3 % → 2.0 % |  |
| elm | charge_exchange | Sn-120 | O0178013 | 35 | table | 32 → 32 | 7.0 % → 9.4 % | 10.0 → 11.2 % |
| elm | charge_exchange | Sn-120 | O0178012 | 45 | table | 32 → 32 | 20.2 % → 15.4 % | 10.0 → 11.2 % |
| elm | charge_exchange | Zr-90 | O0178011 | 25 | table | 33 → 32 | 7.0 % → 5.1 % | 10.0 → 11.2 % |
| elm | charge_exchange | Zr-90 | O0178010 | 35 | table | 31 → 32 | 7.0 % → 8.4 % | 10.0 → 11.2 % |
| elm | charge_exchange | Zr-90 | O0178009 | 45 | table | 32 → 32 | 17.9 % → 15.8 % | 10.0 → 11.2 % |
| elm | elastic_ay | Ca-40 | O0239007 | 14.08 | errors | 26 → 26 | 0.016 → 0.026 |  |
| elm | elastic_ay | Ca-40 | O0239005 | 15.65 | errors | 28 → 28 | 0.016 → 0.026 |  |
| elm | elastic_ay | Ca-40 | O0239003 | 16.25 | errors | 27 → 27 | 0.016 → 0.026 |  |
| elm | elastic_ay | Ca-40 | O1199009 | 26.3 | **dropped** | 29 |  |  |
| elm | elastic_ay | Ca-40 | O1199008 | 35 | **dropped** | 31 |  |  |
| elm | elastic_ay | Ca-40 | O1199009 | 40 | **dropped** | 32 |  |  |
| elm | elastic_ay | Ca-48 | O0239019 | 14.03 | errors | 26 → 26 | 0.017 → 0.026 |  |
| elm | elastic_ay | Ca-48 | O0239017 | 15.05 | errors | 27 → 27 | 0.015 → 0.025 |  |
| elm | elastic_ay | Ca-48 | O0239015 | 15.63 | errors | 26 → 26 | 0.018 → 0.027 |  |
| elm | elastic_ay | Ni-64 | O0169005 | 20.4 | errors | 30 → 30 | 0.008 → 0.022 |  |
| elm | elastic_ay | Sn-116 | O0169017 | 20.4 | errors | 27 → 27 | 0.008 → 0.022 |  |
| elm | elastic_ay | Sn-118 | O0169019 | 20.4 | errors | 29 → 29 | 0.008 → 0.022 |  |
| elm | elastic_ay | Sn-120 | O0169021 | 20.4 | errors | 30 → 30 | 0.008 → 0.022 |  |
| elm | elastic_ay | Sn-120 | O0169027 | 24.6 | errors | 20 → 20 | 0.008 → 0.022 |  |
| elm | elastic_ay | Sn-120 | O0328011 | 40 | errors | 34 → 34 | 0.002 → 0.047 | 5.4 → 1.8 % |
| elm | elastic_ay | Sn-122 | O0169023 | 20.4 | errors | 29 → 29 | 0.008 → 0.022 |  |
| elm | elastic_ay | Sn-124 | O0169025 | 20.4 | errors | 27 → 27 | 0.008 → 0.022 |  |
| elm | elastic_ay | Sr-86 | O0169007 | 24.6 | errors | 29 → 29 | 0.007 → 0.021 |  |
| elm | elastic_ay | Sr-88 | O0169009 | 24.6 | errors | 29 → 29 | 0.007 → 0.021 |  |
| elm | elastic_diff_xs | Ba-138 | C0893040 | 16 | errors | 30 → 30 | 1.0 % → 2.0 % |  |
| elm | elastic_diff_xs | Ba-138 | O2532003 | 23 | errors | 22 → 22 | 0.3 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-40 | 12785002 | 11.91 | errors | 26 → 26 | 3.4 % → 3.4 % |  |
| elm | elastic_diff_xs | Ca-40 | 12785002 | 13.9 | errors | 27 → 27 | 3.1 % → 3.1 % |  |
| elm | elastic_diff_xs | Ca-40 | 12996002 | 13.905 | errors | 14 → 14 | 3.4 % → 3.4 % |  |
| elm | elastic_diff_xs | Ca-40 | O0253017 | 13.98 | errors | 34 → 34 | 3.6 % → 3.6 % |  |
| elm | elastic_diff_xs | Ca-40 | O0239006 | 14.08 | errors | 27 → 27 | 3.1 % → 3.7 % | 5.0 → 10.0 % |
| elm | elastic_diff_xs | Ca-40 | O0253017 | 14.51 | errors | 36 → 36 | 3.6 % → 3.6 % |  |
| elm | elastic_diff_xs | Ca-40 | O0384002 | 14.6 | **dropped** | 25 |  |  |
| elm | elastic_diff_xs | Ca-40 | O0253017 | 15.57 | errors | 36 → 36 | 3.6 % → 3.6 % |  |
| elm | elastic_diff_xs | Ca-40 | O0239004 | 15.65 | errors | 27 → 27 | 1.5 % → 2.5 % | 5.0 → 10.0 % |
| elm | elastic_diff_xs | Ca-40 | O0253017 | 15.97 | errors | 34 → 34 | 3.6 % → 3.6 % |  |
| elm | elastic_diff_xs | Ca-40 | C0893002 | 16 | errors | 30 → 30 | 1.5 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-40 | O0239002 | 16.25 | errors | 27 → 27 | 1.4 % → 2.4 % | 5.0 → 10.0 % |
| elm | elastic_diff_xs | Ca-40 | O0253017 | 16.57 | errors | 26 → 26 | 3.6 % → 3.6 % |  |
| elm | elastic_diff_xs | Ca-40 | 12996002 | 16.916 | errors | 27 → 27 | 2.4 % → 2.4 % |  |
| elm | elastic_diff_xs | Ca-40 | O0384003 | 17.3 | **dropped** | 23 |  |  |
| elm | elastic_diff_xs | Ca-40 | O0253017 | 17.57 | errors | 36 → 36 | 3.6 % → 3.6 % |  |
| elm | elastic_diff_xs | Ca-40 | O0254010 | 17.8 | **dropped** | 23 |  |  |
| elm | elastic_diff_xs | Ca-40 | O0253017 | 18.57 | errors | 36 → 36 | 3.6 % → 3.6 % |  |
| elm | elastic_diff_xs | Ca-40 | O0253017 | 19.57 | errors | 36 → 36 | 3.6 % → 3.6 % |  |
| elm | elastic_diff_xs | Ca-40 | O0253017 | 20.57 | errors | 37 → 37 | 3.6 % → 3.6 % |  |
| elm | elastic_diff_xs | Ca-40 | C0624002 | 21 | errors | 59 → 59 | 2.0 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-40 | O0253017 | 21.68 | errors | 36 → 36 | 3.6 % → 3.6 % |  |
| elm | elastic_diff_xs | Ca-40 | C0624002 | 23.5 | errors | 62 → 62 | 2.1 % → 2.1 % |  |
| elm | elastic_diff_xs | Ca-40 | C0624002 | 26.3 | errors | 60 → 60 | 2.0 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-40 | O0142004 | 30.3 | errors | 80 → 80 | 3.3 % → 3.3 % |  |
| elm | elastic_diff_xs | Ca-40 | O0208006 | 40 | errors | 64 → 64 | 5.0 % → 5.0 % |  |
| elm | elastic_diff_xs | Ca-40 | C0624002 | 48 | errors | 48 → 48 | 2.3 % → 2.3 % |  |
| elm | elastic_diff_xs | Ca-40 | O0382002 | 55 | **dropped** | 18 |  |  |
| elm | elastic_diff_xs | Ca-40 | O0211004 | 61.4 | **dropped** | 36 |  |  |
| elm | elastic_diff_xs | Ca-40 | O0211012 | 61.4 | errors | 35 → 35 | 5.0 % → 5.0 % | 5.0 → 11.2 % |
| elm | elastic_diff_xs | Ca-40 | E0166012 | 65 | errors | 30 → 30 | 1.1 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-40 | T0101002 | 80 | errors | 45 → 45 | 2.5 % → 2.5 % |  |
| elm | elastic_diff_xs | Ca-40 | T0101002 | 135 | errors | 43 → 43 | 1.8 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-40 | T0101002 | 160 | errors | 43 → 43 | 2.0 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-40 | O0365010 | 181.5 | errors | 22 → 22 | 2.6 % → 2.6 % |  |
| elm | elastic_diff_xs | Ca-48 | O0387002 | 12 | **dropped** | 22 |  |  |
| elm | elastic_diff_xs | Ca-48 | O0239018 | 14.03 | errors | 27 → 27 | 1.6 % → 2.6 % | 5.0 → 10.0 % |
| elm | elastic_diff_xs | Ca-48 | O0239016 | 15.05 | errors | 28 → 28 | 1.8 % → 2.7 % | 5.0 → 10.0 % |
| elm | elastic_diff_xs | Ca-48 | O0239014 | 15.63 | errors | 27 → 27 | 1.5 % → 2.5 % | 5.0 → 10.0 % |
| elm | elastic_diff_xs | Ca-48 | C0624005 | 21 | errors | 48 → 48 | 1.0 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-48 | C0624005 | 25 | errors | 49 → 49 | 1.1 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-48 | C0624005 | 30 | errors | 49 → 49 | 1.1 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-48 | C0624005 | 35 | errors | 49 → 49 | 0.9 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-48 | C0624005 | 40 | errors | 48 → 48 | 1.1 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-48 | C0624005 | 45 | errors | 49 → 49 | 1.1 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-48 | C0624005 | 48.4 | errors | 48 → 48 | 1.1 % → 2.0 % |  |
| elm | elastic_diff_xs | Ca-48 | E0166016 | 65 | errors | 23 → 23 | 1.7 % → 2.0 % |  |
| elm | elastic_diff_xs | Mo-92 | O0471007 | 12.52 | errors | 7 → 7 | 2.8 % → 6.6 % |  |
| elm | elastic_diff_xs | Mo-92 | O0549003 | 19.85 | errors | 37 → 37 | 2.0 % → 4.5 % |  |
| elm | elastic_diff_xs | Mo-92 | C0622002 | 24.886 | **dropped** | 19 |  |  |
| elm | elastic_diff_xs | Mo-92 | C0622002 | 29.841 | **dropped** | 34 |  |  |
| elm | elastic_diff_xs | Mo-92 | O0549003 | 30.3 | errors | 30 → 30 | 2.0 % → 4.5 % |  |
| elm | elastic_diff_xs | Mo-92 | C0622002 | 34.901 | **dropped** | 31 |  |  |
| elm | elastic_diff_xs | Mo-92 | C0622002 | 45.296 | **dropped** | 27 |  |  |
| elm | elastic_diff_xs | Mo-92 | O0549003 | 49.45 | errors | 51 → 51 | 2.0 % → 4.5 % |  |
| elm | elastic_diff_xs | Mo-94 | O0471008 | 12.52 | errors | 8 → 8 | 2.8 % → 6.6 % |  |
| elm | elastic_diff_xs | Mo-94 | O0580002 | 25.6 | **dropped** | 42 |  |  |
| elm | elastic_diff_xs | Mo-94 | O0549005 | 49.45 | errors | 37 → 37 | 2.3 % → 4.6 % |  |
| elm | elastic_diff_xs | Ni-64 | O0458004 | 12 | **dropped** | 23 |  |  |
| elm | elastic_diff_xs | Ni-64 | E1201012 | 65 | errors | 34 → 34 | 1.0 % → 2.0 % |  |
| elm | elastic_diff_xs | Pb-206 | 22048024 | 21.6 | errors | 49 → 49 | 5.2 % → 5.2 % |  |
| elm | elastic_diff_xs | Pb-206 | C0672002 | 35 | errors | 27 → 27 | 0.3 % → 2.0 % |  |
| elm | elastic_diff_xs | Pb-208 | O0552008 | 12.98 | errors | 13 → 13 | 0.8 % → 2.0 % |  |
| elm | elastic_diff_xs | Pb-208 | C0893042 | 16 | errors | 30 → 30 | 1.5 % → 2.0 % |  |
| elm | elastic_diff_xs | Pb-208 | 13685002 | 16.9 | errors | 29 → 29 | 3.3 % → 3.3 % |  |
| elm | elastic_diff_xs | Pb-208 | O0287004 | 21 | **dropped** | 55 |  |  |
| elm | elastic_diff_xs | Pb-208 | O0287011 | 21 | errors | 59 → 59 | 2.3 % → 2.3 % |  |
| elm | elastic_diff_xs | Pb-208 | O0287005 | 24.1 | **dropped** | 66 |  |  |
| elm | elastic_diff_xs | Pb-208 | O0287012 | 24.1 | errors | 59 → 59 | 2.2 % → 2.2 % |  |
| elm | elastic_diff_xs | Pb-208 | 10871002 | 26 | errors | 29 → 29 | 5.5 % → 5.5 % |  |
| elm | elastic_diff_xs | Pb-208 | O0287006 | 26.3 | **dropped** | 91 |  |  |
| elm | elastic_diff_xs | Pb-208 | O0287013 | 26.3 | errors | 60 → 60 | 2.1 % → 2.1 % |  |
| elm | elastic_diff_xs | Pb-208 | 12701005 | 30.3 | errors | 34 → 34 | 3.3 % → 3.3 % |  |
| elm | elastic_diff_xs | Pb-208 | O0142011 | 30.3 | errors | 72 → 72 | 4.2 % → 4.2 % |  |
| elm | elastic_diff_xs | Pb-208 | O0287007 | 30.3 | **dropped** | 91 |  |  |
| elm | elastic_diff_xs | Pb-208 | O0287014 | 30.3 | errors | 61 → 61 | 1.8 % → 2.0 % |  |
| elm | elastic_diff_xs | Pb-208 | O0157004 | 30.8 | errors | 67 → 67 | 4.0 % → 7.6 % |  |
| elm | elastic_diff_xs | Pb-208 | O0225146 | 35 | **dropped** | 23 |  |  |
| elm | elastic_diff_xs | Pb-208 | O0287008 | 35 | **dropped** | 108 |  |  |
| elm | elastic_diff_xs | Pb-208 | O0287015 | 35 | errors | 57 → 57 | 1.8 % → 2.0 % |  |
| elm | elastic_diff_xs | Pb-208 | 12701005 | 40 | errors | 34 → 34 | 4.2 % → 4.2 % |  |
| elm | elastic_diff_xs | Pb-208 | O0208009 | 40 | errors | 65 → 65 | 3.0 % → 3.0 % |  |
| elm | elastic_diff_xs | Pb-208 | O0287009 | 45 | **dropped** | 51 |  |  |
| elm | elastic_diff_xs | Pb-208 | O0287016 | 45 | errors | 61 → 61 | 1.9 % → 2.0 % |  |
| elm | elastic_diff_xs | Pb-208 | O0287010 | 47.3 | **dropped** | 58 |  |  |
| elm | elastic_diff_xs | Pb-208 | O0287017 | 47.3 | errors | 62 → 62 | 2.0 % → 2.0 % |  |
| elm | elastic_diff_xs | Pb-208 | O0211009 | 61.4 | **dropped** | 47 |  |  |
| elm | elastic_diff_xs | Pb-208 | O0211017 | 61.4 | errors | 47 → 47 | 8.0 % → 8.0 % | 5.0 → 11.2 % |
| elm | elastic_diff_xs | Pb-208 | E1201014 | 65 | errors | 51 → 51 | 0.9 % → 2.0 % |  |
| elm | elastic_diff_xs | Pb-208 | T0101004 | 80 | errors | 59 → 59 | 1.9 % → 2.0 % |  |
| elm | elastic_diff_xs | Pb-208 | 22987004 | 96 | errors | 30 → 30 | 5.9 % → 8.0 % |  |
| elm | elastic_diff_xs | Pb-208 | T0101004 | 121 | errors | 73 → 73 | 3.0 % → 3.0 % |  |
| elm | elastic_diff_xs | Pb-208 | T0101004 | 160 | errors | 70 → 70 | 2.7 % → 2.7 % |  |
| elm | elastic_diff_xs | Pb-208 | O0259002 | 200 | **dropped** | 65 |  |  |
| elm | elastic_diff_xs | Pb-208 | O0272002 | 200 | **dropped** | 75 |  |  |
| elm | elastic_diff_xs | Sn-116 | 10817006 | 11 | errors | 28 → 28 | 3.5 % → 10.0 % |  |
| elm | elastic_diff_xs | Sn-116 | C0893030 | 16 | errors | 30 → 30 | 1.6 % → 2.0 % |  |
| elm | elastic_diff_xs | Sn-116 | 10817006 | 24 | errors | 33 → 33 | 5.0 % → 9.3 % |  |
| elm | elastic_diff_xs | Sn-116 | O0211008 | 61.4 | **dropped** | 47 |  |  |
| elm | elastic_diff_xs | Sn-116 | O0211016 | 61.4 | errors | 47 → 47 | 10.0 % → 10.0 % | 5.0 → 11.2 % |
| elm | elastic_diff_xs | Sn-118 | 10817007 | 11 | errors | 28 → 28 | 3.0 % → 10.0 % |  |
| elm | elastic_diff_xs | Sn-118 | 10817007 | 24 | errors | 25 → 25 | 2.2 % → 9.8 % |  |
| elm | elastic_diff_xs | Sn-120 | 10817008 | 11 | errors | 28 → 28 | 3.0 % → 10.0 % |  |
| elm | elastic_diff_xs | Sn-120 | C0893032 | 16 | errors | 30 → 30 | 1.0 % → 2.0 % |  |
| elm | elastic_diff_xs | Sn-120 | O0142010 | 30.3 | errors | 80 → 80 | 4.1 % → 4.1 % |  |
| elm | elastic_diff_xs | Sn-120 | O0124004 | 30.4 | errors | 42 → 42 | 1.9 % → 5.3 % |  |
| elm | elastic_diff_xs | Sn-120 | O0328007 | 40 | errors | 64 → 64 | 0.4 % → 6.4 % |  |
| elm | elastic_diff_xs | Sn-120 | T0108009 | 134.7 | errors | 17 → 17 | 5.0 % → 5.0 % |  |
| elm | elastic_diff_xs | Sn-120 | E2042007 | 200 | errors | 28 → 28 | 1.0 % → 2.0 % |  |
| elm | elastic_diff_xs | Sn-122 | 10817009 | 11 | errors | 28 → 28 | 3.0 % → 10.0 % |  |
| elm | elastic_diff_xs | Sn-124 | 10817010 | 11 | errors | 28 → 28 | 3.5 % → 10.0 % |  |
| elm | elastic_diff_xs | Sn-124 | 14662004 | 11 | **dropped** | 16 |  |  |
| elm | elastic_diff_xs | Sn-124 | C0893034 | 16 | errors | 30 → 30 | 1.3 % → 2.0 % |  |
| elm | elastic_diff_xs | Sn-124 | 10817010 | 24 | errors | 25 → 25 | 8.7 % → 10.6 % |  |
| elm | elastic_diff_xs | Zr-90 | O0372013 | 14.71 | **dropped** | 13 |  |  |
| elm | elastic_diff_xs | Zr-90 | C0893028 | 16 | errors | 30 → 30 | 0.9 % → 2.0 % |  |
| elm | elastic_diff_xs | Zr-90 | O0370002 | 18.8 | **dropped** | 36 |  |  |
| elm | elastic_diff_xs | Zr-90 | O0208008 | 40 | errors | 65 → 65 | 4.0 % → 4.0 % |  |
| elm | elastic_diff_xs | Zr-90 | O0211007 | 61.4 | **dropped** | 47 |  |  |
| elm | elastic_diff_xs | Zr-90 | O0211015 | 61.4 | errors | 47 → 47 | 10.0 % → 10.0 % | 5.0 → 11.2 % |
| elm | elastic_diff_xs | Zr-90 | E0166028 | 65 | errors | 26 → 26 | 0.8 % → 2.0 % |  |
| elm | elastic_diff_xs | Zr-90 | T0101003 | 80 | errors | 60 → 60 | 1.8 % → 2.0 % |  |
| elm | elastic_diff_xs | Zr-90 | T0101003 | 135 | errors | 89 → 89 | 4.1 % → 4.1 % |  |
| elm | elastic_diff_xs | Zr-90 | T0101003 | 160 | errors | 52 → 52 | 2.3 % → 2.3 % |  |
| elm | elastic_diff_xs | Zr-92 | O0372014 | 14.25 | **dropped** | 13 |  |  |
| elm | elastic_diff_xs | Zr-92 | O0545002 | 19.4 | errors | 29 → 29 | 1.9 % → 3.6 % |  |
| elm | elastic_diff_xs | Zr-92 | O0788015 | 49.35 | errors | 37 → 37 | 6.2 % → 6.2 % |  |
| elm | elastic_diff_xs | Zr-94 | O0545006 | 19.4 | errors | 29 → 29 | 1.9 % → 3.6 % |  |
| elm | elastic_diff_xs | Zr-94 | O0788019 | 49.35 | errors | 35 → 35 | 6.7 % → 6.7 % |  |
| elm | elastic_diff_xs | Zr-96 | O0788018 | 49.35 | errors | 37 → 37 | 4.9 % → 4.9 % |  |
| kduq_evaluated | neutron_elastic | Ca-0 | 10633005 | 11.01 | errors | 29 → 29 | 6.1 % → 4.9 % | 5.0 → 3.5 % |
| kduq_evaluated | neutron_elastic | Co-59 | 10633009 | 11.01 | errors | 27 → 27 | 5.3 % → 4.0 % | 5.0 → 3.5 % |
| kduq_evaluated | neutron_elastic | In-0 | 10633016 | 11.01 | errors | 26 → 26 | 5.3 % → 4.0 % | 5.0 → 3.5 % |
| kduq_evaluated | neutron_elastic | Mg-0 | 10633002 | 11.01 | errors | 29 → 29 | 6.1 % → 5.0 % | 5.0 → 3.5 % |
| kduq_evaluated | neutron_elastic | Mn-55 | 10633007 | 11.01 | errors | 29 → 29 | 4.6 % → 3.0 % | 5.0 → 3.5 % |
| kduq_evaluated | neutron_elastic | Nb-93 | 10633011 | 11.01 | errors | 29 → 29 | 6.1 % → 5.0 % | 5.0 → 3.5 % |
| kduq_evaluated | neutron_elastic | Ni-0 | 10633010 | 11.01 | errors | 28 → 28 | 4.6 % → 3.0 % | 5.0 → 3.5 % |
| kduq_evaluated | neutron_elastic | Pb-206 | 10633020 | 11.01 | errors | 26 → 26 | 4.9 % → 3.5 % | 5.0 → 3.5 % |
| kduq_evaluated | neutron_elastic | Pb-208 | 12701005 | 30.3 | errors | 34 → 34 | 4.2 % → 3.3 % | 5.0 → 2.6 % |
| kduq_evaluated | neutron_elastic | Pb-208 | 12701005 | 40 | errors | 34 → 34 | 5.0 % → 4.2 % | 5.0 → 2.6 % |
| kduq_evaluated | neutron_elastic | S-0 | 10633004 | 11.01 | errors | 29 → 29 | 5.4 % → 4.1 % | 5.0 → 3.5 % |
| kduq_evaluated | neutron_elastic | Sn-116 | 10817006 | 11 | errors | 28 → 28 | 3.5 % → 10.0 % |  |
| kduq_evaluated | neutron_elastic | Sn-116 | 10817006 | 24 | errors | 33 → 33 | 5.0 % → 9.3 % |  |
| kduq_evaluated | neutron_elastic | Sn-118 | 10817007 | 11 | errors | 28 → 28 | 3.0 % → 10.0 % |  |
| kduq_evaluated | neutron_elastic | Sn-124 | 10817010 | 11 | errors | 28 → 28 | 3.5 % → 10.0 % |  |
| kduq_evaluated | neutron_elastic | Sn-124 | 10817010 | 24 | errors | 25 → 25 | 8.7 % → 10.6 % |  |
| kduq_evaluated | neutron_total | Ca-40 | 13569010 | nan | errors | 205 → 205 | 1.2 % → 1.2 % | 5.0 → 3.0 % |
| kduq_evaluated | neutron_total | Pb-208 | 13569018 | nan | errors | 205 → 205 | 0.0 % → 0.0 % | 5.0 → 0.5 % |
| kduq_evaluated | neutron_total | Zr-90 | 13569012 | nan | errors | 205 → 205 | 0.2 % → 0.2 % | 5.0 → 3.0 % |
| kduq_evaluated | proton_ay | Fe-54 | O0091003 | 20.4 | errors | 29 → 29 | 0.010 → 0.022 |  |
| kduq_evaluated | proton_ay | Fe-54 | O0091003 | 24.6 | errors | 30 → 30 | 0.010 → 0.022 |  |
| kduq_evaluated | proton_ay | Fe-56 | O0091009 | 20.4 | errors | 30 → 30 | 0.010 → 0.026 |  |
| kduq_evaluated | proton_ay | Fe-56 | O0091009 | 24.6 | errors | 30 → 30 | 0.010 → 0.022 |  |
| kduq_evaluated | proton_ay | Ni-58 | O0091015 | 24.6 | errors | 30 → 30 | 0.010 → 0.022 |  |
| kduq_evaluated | proton_ay | Ni-60 | O0091019 | 24.6 | errors | 30 → 30 | 0.010 → 0.022 |  |
| kduq_evaluated | proton_ay | Sn-120 | O0169021 | 20.4 | errors | 30 → 30 | 0.008 → 0.022 |  |
| kduq_evaluated | proton_ay | Sn-120 | O0169027 | 24.6 | errors | 20 → 20 | 0.008 → 0.022 |  |
| kduq_evaluated | proton_ay | Sn-120 | O0328011 | 40 | errors | 34 → 34 | 0.002 → 0.047 | 5.0 → 1.8 % |
| kduq_evaluated | proton_elastic | Al-27 | O0083019 | 35.2 | **dropped** | 27 |  |  |
| kduq_evaluated | proton_elastic | Bi-209 | O0553014 | 78 | **dropped** | 13 |  |  |
| kduq_evaluated | proton_elastic | Bi-209 | O0553006 | 153 | **dropped** | 22 |  |  |
| kduq_evaluated | proton_elastic | Ca-40 | O0211012 | 61.4 | errors | 35 → 35 | 5.0 % → 5.0 % | 5.0 → 11.2 % |
| kduq_evaluated | proton_elastic | Ca-40 | O0553010 | 75 | **dropped** | 9 |  |  |
| kduq_evaluated | proton_elastic | Ca-40 | T0101002 | 80 | errors | 45 → 45 | 2.5 % → 2.5 % | 5.0 → 10.0 % |
| kduq_evaluated | proton_elastic | Ca-40 | T0101002 | 135 | errors | 43 → 43 | 1.8 % → 1.8 % | 5.0 → 10.0 % |
| kduq_evaluated | proton_elastic | Ca-40 | O0553004 | 152 | **dropped** | 28 |  |  |
| kduq_evaluated | proton_elastic | Ca-40 | T0101002 | 160 | errors | 43 → 43 | 2.0 % → 2.0 % | 5.0 → 10.0 % |
| kduq_evaluated | proton_elastic | Fe-54 | O0091002 | 17.2 | errors | 30 → 30 | 0.9 % → 3.1 % |  |
| kduq_evaluated | proton_elastic | Fe-54 | O0079006 | 19.6 | **dropped** | 30 |  |  |
| kduq_evaluated | proton_elastic | Fe-54 | O0091002 | 20.4 | errors | 30 → 30 | 0.9 % → 3.1 % |  |
| kduq_evaluated | proton_elastic | Fe-54 | O0091002 | 24.6 | errors | 30 → 30 | 0.9 % → 3.1 % |  |
| kduq_evaluated | proton_elastic | Fe-54 | O0456002 | 39.8 | errors | 55 → 55 | 3.0 % → 4.2 % |  |
| kduq_evaluated | proton_elastic | Fe-56 | O0142005 | 30.3 | errors | 80 → 80 | 2.6 % → 2.6 % | 5.0 → 1.3 % |
| kduq_evaluated | proton_elastic | Fe-56 | O0083016 | 35.2 | **dropped** | 30 |  |  |
| kduq_evaluated | proton_elastic | Fe-56 | O0456003 | 39.8 | errors | 41 → 41 | 2.8 % → 4.1 % |  |
| kduq_evaluated | proton_elastic | Ni-58 | O0446002 | 10.7 | **dropped** | 15 |  |  |
| kduq_evaluated | proton_elastic | Ni-58 | O0446002 | 14.4 | **dropped** | 15 |  |  |
| kduq_evaluated | proton_elastic | Ni-58 | O0446002 | 15.4 | **dropped** | 15 |  |  |
| kduq_evaluated | proton_elastic | Ni-58 | O0434008 | 21.3 | errors | 34 → 34 | 3.0 % → 5.8 % |  |
| kduq_evaluated | proton_elastic | Ni-58 | O0302005 | 160 | errors | 33 → 33 | 0.6 % → 5.0 % | 5.0 → 7.0 % |
| kduq_evaluated | proton_elastic | Ni-60 | O0446003 | 14.4 | **dropped** | 15 |  |  |
| kduq_evaluated | proton_elastic | Ni-60 | O0446003 | 15.4 | **dropped** | 15 |  |  |
| kduq_evaluated | proton_elastic | Ni-60 | O0142008 | 30.3 | errors | 80 → 80 | 2.8 % → 2.8 % | 5.0 → 1.3 % |
| kduq_evaluated | proton_elastic | Ni-60 | O0157002 | 30.8 | errors | 75 → 75 | 2.6 % → 6.9 % |  |
| kduq_evaluated | proton_elastic | Pb-208 | O0142011 | 30.3 | errors | 72 → 72 | 4.2 % → 4.2 % | 5.0 → 1.0 % |
| kduq_evaluated | proton_elastic | Pb-208 | O0211017 | 61.4 | errors | 47 → 47 | 8.0 % → 8.0 % | 5.0 → 11.2 % |
| kduq_evaluated | proton_elastic | Pb-208 | T0101004 | 80 | errors | 59 → 59 | 1.9 % → 1.9 % | 5.0 → 10.0 % |
| kduq_evaluated | proton_elastic | Pb-208 | T0101004 | 121 | errors | 73 → 73 | 3.0 % → 3.0 % | 5.0 → 10.0 % |
| kduq_evaluated | proton_elastic | Pb-208 | O0302002 | 160 | errors | 44 → 44 | 0.4 % → 5.0 % | 5.0 → 7.0 % |
| kduq_evaluated | proton_elastic | Pb-208 | T0101004 | 182 | errors | 51 → 51 | 2.6 % → 2.6 % | 5.0 → 10.0 % |
| kduq_evaluated | proton_elastic | Pb-208 | O0287002 | 185 | errors | 18 → 18 | 5.0 % → 5.0 % | 5.0 → 8.3 % |
| kduq_evaluated | proton_elastic | Si-28 | O0254009 | 17.8 | **dropped** | 19 |  |  |
| kduq_evaluated | proton_elastic | Si-28 | O0124002 | 30.4 | errors | 44 → 44 | 2.3 % → 5.4 % |  |
| kduq_evaluated | proton_elastic | Sn-120 | O0169020 | 20.4 | errors | 30 → 30 | 1.9 % → 2.8 % |  |
| kduq_evaluated | proton_elastic | Sn-120 | O0169026 | 24.6 | errors | 21 → 21 | 2.8 % → 3.4 % |  |
| kduq_evaluated | proton_elastic | Sn-120 | O0142010 | 30.3 | errors | 80 → 80 | 4.1 % → 4.1 % | 5.0 → 1.2 % |
| kduq_evaluated | proton_elastic | Sn-120 | O0328007 | 40 | errors | 64 → 64 | 0.4 % → 6.4 % | 5.0 → 5.4 % |
| kduq_evaluated | proton_elastic | Sn-120 | O0300005 | 100.4 | errors | 26 → 26 | 6.0 % → 7.2 % | 5.0 → 8.0 % |
| kduq_evaluated | proton_elastic | Zr-90 | O0372013 | 14.71 | **dropped** | 13 |  |  |
| kduq_evaluated | proton_elastic | Zr-90 | O0370002 | 18.8 | **dropped** | 36 |  |  |
| kduq_evaluated | proton_elastic | Zr-90 | O0211015 | 61.4 | errors | 47 → 47 | 10.0 % → 10.0 % | 5.0 → 11.2 % |
| kduq_evaluated | proton_elastic | Zr-90 | T0101003 | 80 | errors | 60 → 60 | 1.8 % → 1.8 % | 5.0 → 10.0 % |
| kduq_evaluated | proton_elastic | Zr-90 | O0300004 | 100.4 | errors | 35 → 35 | 6.0 % → 7.2 % | 5.0 → 8.0 % |
| kduq_evaluated | proton_elastic | Zr-90 | T0101003 | 135 | errors | 89 → 89 | 4.1 % → 4.1 % | 5.0 → 10.0 % |
| kduq_evaluated | proton_elastic | Zr-90 | T0101003 | 160 | errors | 52 → 52 | 2.3 % → 2.3 % | 5.0 → 10.0 % |
| kduq_evaluated | proton_reaction | Ca-40 | O0341003 | nan | errors | 17 → 17 | 5.0 % → 5.0 % | 5.0 → 4.5 % |
| chuq_evaluated | neutron_elastic | Bi-209 | 10633022 | 11.01 | errors | 29 → 29 | 4.6 % → 3.0 % | 5.0 → 3.5 % |
| chuq_evaluated | neutron_elastic | Ca-0 | 10633005 | 11.01 | errors | 29 → 29 | 6.1 % → 4.9 % | 5.0 → 3.5 % |
| chuq_evaluated | neutron_elastic | Co-59 | 10633009 | 11.01 | errors | 27 → 27 | 5.3 % → 4.0 % | 5.0 → 3.5 % |
| chuq_evaluated | neutron_elastic | Ho-165 | 10633018 | 11.01 | errors | 26 → 26 | 5.3 % → 4.0 % | 5.0 → 3.5 % |
| chuq_evaluated | neutron_elastic | Mn-55 | 10633007 | 11.01 | errors | 29 → 29 | 4.6 % → 3.0 % | 5.0 → 3.5 % |
| chuq_evaluated | neutron_elastic | Mo-100 | 10633015 | 11.01 | errors | 27 → 27 | 5.7 % → 4.5 % | 5.0 → 3.5 % |
| chuq_evaluated | neutron_elastic | Mo-92 | 10633012 | 11.01 | errors | 27 → 27 | 5.0 % → 3.5 % | 5.0 → 3.5 % |
| chuq_evaluated | neutron_elastic | Mo-96 | 10633013 | 11.01 | errors | 27 → 27 | 4.8 % → 3.3 % | 5.0 → 3.5 % |
| chuq_evaluated | neutron_elastic | Mo-98 | 10633014 | 11.01 | errors | 27 → 27 | 5.3 % → 4.0 % | 5.0 → 3.5 % |
| chuq_evaluated | neutron_elastic | Nb-93 | 10633011 | 11.01 | errors | 29 → 29 | 6.1 % → 5.0 % | 5.0 → 3.5 % |
| chuq_evaluated | neutron_elastic | Pb-206 | 10633020 | 11.01 | errors | 26 → 26 | 4.9 % → 3.5 % | 5.0 → 3.5 % |
| chuq_evaluated | neutron_elastic | Sn-120 | 10633017 | 11.01 | errors | 28 → 28 | 5.1 % → 3.7 % | 5.0 → 3.5 % |
| chuq_evaluated | neutron_elastic | V-51 | 10633006 | 11.01 | errors | 26 → 26 | 4.6 % → 3.0 % | 5.0 → 3.5 % |
| chuq_evaluated | proton_ay | Cd-106 | O1104003 | 22.3 | errors | 27 → 27 | 0.006 → 0.012 |  |
| chuq_evaluated | proton_ay | Cd-108 | O1104005 | 22.3 | errors | 30 → 30 | 0.006 → 0.012 |  |
| chuq_evaluated | proton_ay | Cd-110 | O0169011 | 20.4 | errors | 30 → 30 | 0.007 → 0.021 |  |
| chuq_evaluated | proton_ay | Cd-110 | O1104007 | 22.3 | errors | 28 → 28 | 0.006 → 0.012 |  |
| chuq_evaluated | proton_ay | Cd-112 | O1104009 | 22.3 | errors | 29 → 29 | 0.006 → 0.012 |  |
| chuq_evaluated | proton_ay | Cd-114 | O1104011 | 22.3 | errors | 30 → 30 | 0.006 → 0.012 |  |
| chuq_evaluated | proton_ay | Cd-116 | O1104013 | 22.3 | errors | 31 → 31 | 0.006 → 0.012 |  |
| chuq_evaluated | proton_ay | Co-59 | O0328009 | 40 | errors | 22 → 22 | 0.002 → 0.052 | 5.0 → 1.8 % |
| chuq_evaluated | proton_ay | Fe-54 | O0091003 | 20.4 | errors | 29 → 29 | 0.010 → 0.022 |  |
| chuq_evaluated | proton_ay | Fe-54 | O0091003 | 24.6 | errors | 30 → 30 | 0.010 → 0.022 |  |
| chuq_evaluated | proton_ay | Fe-56 | O0091009 | 20.4 | errors | 30 → 30 | 0.010 → 0.026 |  |
| chuq_evaluated | proton_ay | Fe-56 | O0091009 | 24.6 | errors | 30 → 30 | 0.010 → 0.022 |  |
| chuq_evaluated | proton_ay | Ni-58 | O0091015 | 24.6 | errors | 30 → 30 | 0.010 → 0.022 |  |
| chuq_evaluated | proton_ay | Ni-60 | O0091019 | 24.6 | errors | 30 → 30 | 0.010 → 0.022 |  |
| chuq_evaluated | proton_ay | Ni-62 | O0091023 | 24.6 | errors | 29 → 29 | 0.010 → 0.022 |  |
| chuq_evaluated | proton_ay | Ni-64 | O0169005 | 20.4 | errors | 30 → 30 | 0.008 → 0.022 |  |
| chuq_evaluated | proton_ay | Sn-116 | O0169017 | 20.4 | errors | 27 → 27 | 0.008 → 0.022 |  |
| chuq_evaluated | proton_ay | Sn-118 | O0169019 | 20.4 | errors | 29 → 29 | 0.008 → 0.022 |  |
| chuq_evaluated | proton_ay | Sn-120 | O0169021 | 20.4 | errors | 30 → 30 | 0.008 → 0.022 |  |
| chuq_evaluated | proton_ay | Sn-120 | O0169027 | 24.6 | errors | 20 → 20 | 0.008 → 0.022 |  |
| chuq_evaluated | proton_ay | Sn-120 | O0328011 | 40 | errors | 34 → 34 | 0.002 → 0.047 | 5.0 → 1.8 % |
| chuq_evaluated | proton_ay | Sn-122 | O0169023 | 20.4 | errors | 29 → 29 | 0.008 → 0.022 |  |
| chuq_evaluated | proton_ay | Sn-124 | O0169025 | 20.4 | errors | 27 → 27 | 0.008 → 0.022 |  |
| chuq_evaluated | proton_ay | Sr-88 | O0169009 | 24.6 | errors | 29 → 29 | 0.007 → 0.021 |  |
| chuq_evaluated | proton_ay | Zn-66 | O1109005 | 20.4 | **dropped** | 31 |  |  |
| chuq_evaluated | proton_ay | Zn-68 | O0328010 | 40 | errors | 24 → 24 | 0.002 → 0.065 | 5.0 → 1.8 % |
| chuq_evaluated | proton_elastic | Cd-106 | O1104002 | 22.3 | errors | 28 → 28 | 1.4 % → 2.4 % |  |
| chuq_evaluated | proton_elastic | Cd-108 | O1104004 | 22.3 | errors | 30 → 30 | 1.4 % → 2.4 % |  |
| chuq_evaluated | proton_elastic | Cd-110 | O0169010 | 20.4 | errors | 30 → 30 | 1.6 % → 2.6 % |  |
| chuq_evaluated | proton_elastic | Cd-110 | O1104006 | 22.3 | errors | 27 → 27 | 1.4 % → 2.4 % |  |
| chuq_evaluated | proton_elastic | Cd-112 | O0169012 | 20.4 | errors | 30 → 30 | 1.6 % → 2.6 % |  |
| chuq_evaluated | proton_elastic | Cd-112 | O1104008 | 22.3 | errors | 27 → 27 | 1.4 % → 2.4 % |  |
| chuq_evaluated | proton_elastic | Cd-114 | O0169014 | 20.4 | errors | 28 → 28 | 1.6 % → 2.6 % |  |
| chuq_evaluated | proton_elastic | Cd-114 | O1104010 | 22.3 | errors | 32 → 32 | 1.4 % → 2.4 % |  |
| chuq_evaluated | proton_elastic | Cd-116 | O1104012 | 22.3 | errors | 31 → 31 | 1.4 % → 2.4 % |  |
| chuq_evaluated | proton_elastic | Co-59 | O0328004 | 40 | errors | 65 → 65 | 0.4 % → 7.3 % | 5.0 → 5.4 % |
| chuq_evaluated | proton_elastic | Fe-54 | O0091002 | 17.2 | errors | 30 → 30 | 0.9 % → 3.1 % |  |
| chuq_evaluated | proton_elastic | Fe-54 | O0091002 | 20.4 | errors | 30 → 30 | 0.9 % → 3.1 % |  |
| chuq_evaluated | proton_elastic | Fe-54 | O0091002 | 24.6 | errors | 30 → 30 | 0.9 % → 3.1 % |  |
| chuq_evaluated | proton_elastic | Fe-56 | O0091008 | 17.2 | errors | 30 → 30 | 0.9 % → 3.1 % |  |
| chuq_evaluated | proton_elastic | Fe-56 | O0091008 | 20.4 | errors | 31 → 31 | 0.9 % → 3.1 % |  |
| chuq_evaluated | proton_elastic | Fe-56 | O0091008 | 24.6 | errors | 30 → 30 | 0.9 % → 3.1 % |  |
| chuq_evaluated | proton_elastic | Ge-72 | O1103004 | 22.3 | **dropped** | 25 |  |  |
| chuq_evaluated | proton_elastic | Ge-74 | O1103006 | 22.3 | **dropped** | 26 |  |  |
| chuq_evaluated | proton_elastic | Ni-58 | O0091014 | 20.4 | errors | 30 → 30 | 0.9 % → 2.2 % |  |
| chuq_evaluated | proton_elastic | Ni-58 | O0091014 | 24.6 | errors | 30 → 30 | 0.9 % → 2.2 % |  |
| chuq_evaluated | proton_elastic | Ni-60 | O0091018 | 20.4 | errors | 29 → 29 | 0.9 % → 2.2 % |  |
| chuq_evaluated | proton_elastic | Ni-60 | O0091018 | 24.6 | errors | 30 → 30 | 0.9 % → 2.2 % |  |
| chuq_evaluated | proton_elastic | Ni-62 | O0091022 | 20.4 | errors | 30 → 30 | 0.9 % → 2.2 % |  |
| chuq_evaluated | proton_elastic | Ni-62 | O0091022 | 24.6 | errors | 29 → 29 | 0.9 % → 2.2 % |  |
| chuq_evaluated | proton_elastic | Ni-64 | O0169004 | 20.4 | errors | 29 → 29 | 1.6 % → 2.6 % |  |
| chuq_evaluated | proton_elastic | Se-78 | O1103012 | 22.3 | **dropped** | 33 |  |  |
| chuq_evaluated | proton_elastic | Se-80 | O1103014 | 22.3 | **dropped** | 28 |  |  |
| chuq_evaluated | proton_elastic | Sn-116 | O0169016 | 20.4 | errors | 25 → 25 | 1.9 % → 2.8 % |  |
| chuq_evaluated | proton_elastic | Sn-118 | O0169018 | 20.4 | errors | 27 → 27 | 1.9 % → 2.8 % |  |
| chuq_evaluated | proton_elastic | Sn-120 | O0169020 | 20.4 | errors | 30 → 30 | 1.9 % → 2.8 % |  |
| chuq_evaluated | proton_elastic | Sn-120 | O0169026 | 24.6 | errors | 21 → 21 | 2.8 % → 3.4 % |  |
| chuq_evaluated | proton_elastic | Sn-120 | O0328007 | 40 | errors | 64 → 64 | 0.4 % → 6.4 % | 5.0 → 5.4 % |
| chuq_evaluated | proton_elastic | Sn-122 | O0169022 | 20.4 | errors | 27 → 27 | 1.9 % → 2.8 % |  |
| chuq_evaluated | proton_elastic | Sn-124 | O0169024 | 20.4 | errors | 27 → 27 | 1.9 % → 2.8 % |  |
| chuq_evaluated | proton_elastic | Sr-86 | O0169006 | 24.6 | errors | 29 → 29 | 1.6 % → 2.6 % |  |
| chuq_evaluated | proton_elastic | Sr-88 | O0169008 | 24.6 | errors | 29 → 29 | 1.6 % → 2.6 % |  |
| chuq_evaluated | proton_elastic | Zn-64 | O1109002 | 20.4 | **dropped** | 30 |  |  |
| chuq_evaluated | proton_elastic | Zn-66 | O1109004 | 20.4 | **dropped** | 30 |  |  |
| chuq_evaluated | proton_elastic | Zn-68 | O1109006 | 20.4 | **dropped** | 31 |  |  |
| chuq_evaluated | proton_elastic | Zn-68 | O0328005 | 40 | errors | 64 → 64 | 0.4 % → 6.7 % | 5.0 → 5.4 % |
| chuq_evaluated | proton_elastic | Zn-70 | O1109008 | 20.4 | **dropped** | 30 |  |  |
| test_evaluated | neutron_elastic | Sn-124 | 14662004 | 11 | **dropped** | 16 |  |  |
| test_evaluated | neutron_total | Ni-0 | 14661008 | nan | errors | 113 → 113 | 0.8 % → 0.8 % |  |
| test_evaluated | neutron_total | Ni-58 | 14661007 | nan | errors | 113 → 113 | 0.8 % → 0.8 % |  |
| test_evaluated | neutron_total | Ni-64 | 14661006 | nan | errors | 113 → 113 | 0.7 % → 0.9 % |  |
| test_evaluated | neutron_total | Pb-0 | 14661015 | nan | errors | 113 → 113 | 0.8 % → 0.8 % |  |
| test_evaluated | neutron_total | Rh-103 | 14661005 | nan | errors | 113 → 113 | 4.6 % → 4.6 % |  |
| test_evaluated | neutron_total | Sn-0 | 14661002 | nan | errors | 120 → 120 | 1.4 % → 1.4 % |  |
| test_evaluated | neutron_total | Sn-112 | 14661004 | nan | errors | 120 → 120 | 1.5 % → 1.5 % |  |
| test_evaluated | neutron_total | Sn-124 | 14661003 | nan | errors | 120 → 120 | 1.4 % → 1.4 % |  |
| test_evaluated | proton_reaction | Ca-40 | D0356003 | nan | errors | 6 → 6 | 1.8 % → 1.8 % | 5.0 → 2.0 % |
| test_evaluated | proton_reaction | Pb-208 | D0356006 | nan | errors | 6 → 6 | 2.8 % → 2.8 % | 5.0 → 4.0 % |
| test_evaluated | proton_reaction | Zr-90 | D0356005 | nan | errors | 6 → 6 | 4.0 % → 4.0 % | 5.0 → 2.0 % |
