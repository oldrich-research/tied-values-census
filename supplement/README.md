# Supplement: how often do two published values that physics ties together disagree?
Author: Oldřich Dvořák, research@oldrich.me. Recompute the numbers with `sh run_all.sh [python]` (Python 3.11 or later, `requirements.txt`, about two minutes).
It starts from the prepared files in `input/`, writes `out/`, `tables/` and `figures/`, and compares them with `reference/`, the results printed in the paper.
Some rows are NOT INCLUDED: we omitted rows for which redistribution is restricted or permission is unclear (list below). The printed numbers were computed with all rows; for the missing ones the programs use our stored statistics, never rows, and name the affected results in `out/NOT_RECOMPUTED.txt`.
The keys of all sources and samples of the rows were read a second time before release; what was corrected, which choices remain and which rows are extreme stands below under "Read against the sources".
When each choice was made, what we had seen by then and what it did to a number stands in the next section and, row by row, in `DECISIONS.tsv`.
NOT recomputed in any case: the steps before `input/`, 22 of the 28 outcomes of the recorded forecasts, the counts under the first sample cuts, the counts of looks and of candidate relations, the separation of spectra for the 26 bright systems as a group, the estimate 98 ± 6 J/(mol K).
The run ends with an error code when a recomputed entry or a table differs from `reference/`; figures are compared by bytes and only reported.

## Decisions and when they were taken
All times are UTC in December 2026, from our own clock; nobody outside has certified them. How we know a time: *check sum* = the text was hashed with that time (`first_run/RECEIPTS.tsv`); *date line* = the time stands in the text, whose check sum was taken later; *file time* = only the time stamp of a program or text, which need not be the time of the decision; *log*, *note*, *first report* = our working papers, which are not in this package. "First run" is the first calculation of all relations, in four parts, on 27 December before 02:07; the present programs date from 02:53 on. Differences are cross-checks minus repeats in percentage points, beyond two errors if nothing else is said; every variant changes only the choice named, with the errors of the paper.
The table holds the choices that touch a number, a verdict, the sample or a word such as "beforehand", the weightiest first in each part. All rows, also those without effect on a number, stand in `DECISIONS.tsv`; the last column names them. `first_run/SEAL_RULES.tsv` lists the 28 forecasts with the criteria used in the count and the first or recomputed results where available; later calculations are marked.

**The main comparison**

| No. | What we decided | When (UTC), and how we know | What we had seen | What it did | In the paper | Rows |
|---|---|---|---|---|---|---|
| 1 | Stars in relations 9, 12 and 13 narrowed: giants with faint companions and corrected parallaxes instead of all giants; pairs turning by 1 to 100 degrees a year instead of all pairs whose angle is known to 15 degrees | rules written 27 Dec 00:36:49 (check sum); changed 00:46 to 00:54 (file times, dated forecast) | on the half used for the search: an offset of 7 per cent with printed parallaxes; 73 per cent of the slowest pairs beyond five errors | share beyond two errors 4.5 instead of 30 per cent in 9 (16 if only the parallaxes are corrected), 17 instead of 60 in 12, 14 instead of 20 in 13 (30 if the limit is put on its own angle). Main difference +1.0 instead of **+6.4** with the first sample cuts and the errors of the paper (−2.0 to +15.9; +5.3 to +6.0 in the other readings); at one error +11.5 (+1.7 to +21.1). Limits added in 10, 11 and 14: +1.0 instead of +1.2 | abstract; Secs. I, IV; Tables II, IV, VII | 5, 9 to 11, 30, 31, 127, 140 |
| 2 | Comparison of cross-checks with repeats made the question of the paper; before, it was one factor by which errors are too small | 27 Dec 03:04 (note before the first draft), alone from 03:58 (log) | 16.5 and 16.4, 8.2 and 9.4, 3.3 and 3.4 per cent beyond 2, 3 and 5 errors | the near-tie was found, not foretold; intervals and power do not allow for this. The first draft said "as often", the second "no clear excess" | abstract; Secs. I, II | 2, 81, 100, 104 |
| 3 | Which relation is a cross-check, which a repeat | 27 Dec 02:47 to 03:04 (log) | the failure rates of the first run | +1.0; with 2 and 14 as repeats +4.3, with 14 and 20 exchanged +3.3 | Secs. II, IV; Table IV | 98 |
| 4 | Inclination of eclipsing stars run and left out | run 27 Dec 00:55 (file time), left out 02:53 to 03:04 (log) | 23, 9.5 and 0 per cent of 74 stars beyond 2, 3 and 5 errors | left out because we did not find the 74 again. There are 82 orbit rows for 81 stars; 34 rows match half or twice the period. The first report sets eight giants apart but does not name all eight. We use its shares for the 74 and recompute the 48 stars with equal periods, as planned: 40 per cent beyond two errors. Neither count has the allowance for the size of the stars that the plan asked for. As a fifteenth cross-check: +1.4 with the 74, +2.5 with the 48; with the first sample cuts of 9, 12 and 13 as well +7.5 (−0.9 to +16.8). No reconstruction of the 74 | Sec. II; Table IV | 5, 82, 140, 154 |
| 5 | Data corrected after the main result: angles, errors and secondary data; then every key of the sources read again | 27 Dec 04:01 to 04:09; 28 Dec 17:28 to 22:54 (log) | all results; some checks were set off by extreme rows, others by rules over whole archives | +0.1 becomes +0.5, then +1.0. By relation: 20 +0.45, 7 +0.39, 16 −0.23, 3 −0.08, 19 +0.08, 15 −0.07, 2 +0.03, 17 −0.01, 8 and 10 0.00. One rule for 16 and 17 came after a look at 65Fe (24 and 3 pairs) | Secs. II, VII; "Read against the sources" below | 105 to 107, 119 to 124, 126, 129 to 133 |
| 6 | One vote per relation | by 27 Dec 03:04 (log) | the sizes of the samples; whether other weights had been computed is not known | +1.0; one vote per cluster −0.2, all comparisons pooled −0.4, all clusters pooled −5.2 | Sec. IV; Table IV | 99 |
| 7 | Two errors as the main threshold; one, eight and ten added later | 27 Dec 03:58; ten and eight on 28 Dec (log) | +0.1, −1.2 and −0.2 points at two, three and five errors | now +6.7 at one, +1.0 at two, −0.6 at three, +0.4 at five, +1.14 (+0.06 to +2.29) at eight, +0.92 (+0.06 to +1.83) at ten | Secs. I, IV | 2, 103, 136 |
| 8 | Errors as printed, without the floors and scale factors of the first run; 7, 8 and 20 kept with incomplete errors; 21 to 37 kept out | 27 Dec 02:53 to 03:04 (log) | both sets of errors; 68 per cent points of 1, 4 and 5 | with the enlargements 0.0, without 7, 8 and 20 +0.2 | Sec. II; Table IV | 6, 97 |
| 9 | Equal values taken out in 16 and kept in 17 | 27 Dec 00:47 and 00:54 (file times) | 1,984 of 4,906 pairs of lifetimes equal | share beyond two errors in 16: 20.5 instead of 16.8 per cent; main difference +1.0 instead of +1.6 | Sec. II; Tables IV, V | 19, 29 |
| 10 | Relations added: 6, 7, 16, 17 without a plan, 8, 19 and 20 with a dated one. 19 came after we had seen HD 30339, which stays in; its list of failures used a fixed limit of 0.12 instead of the three scatters written down | 27 Dec 00:47 to 01:38 (file times, check sums) | other results of the same part | only the initial plans +3.4 (11 and 2 relations), with the dated additions −0.7 (12 and 4). 19 without HD 30339: 138 of 673 instead of 139 of 674 beyond two errors; 48 failures in the first run instead of 55 | Tables II, IV, VII | 1, 27, 29, 33, 38, 39, 71, 141, 142 |
| 11 | Timing errors of pulsars (18) taken as printed | 27 Dec 01:18; 04:14 (file time, log) | their small scatter; a remark that they may be doubled | if halved −2.1 instead of +1.0 | Tables II, IV | 56 |
| 12 | Rules for ENSDF frozen, then 460 random rows judged | 28 Dec 22:36 to 22:43 (log, file times) | three rounds of repairs; three of the rows; a trial of the drawing program at 22:33, whether rows were read is not known | no row changed. The bound printed first (−0.31 to +1.40) was wrong and became −0.59 to +1.42 | Sec. II; "Rows still misread" below | 138, 139 |
| 13 | Limits on the size of errors: 60 per cent in 1, 70 in 4, 50 in 15 and 16, 0.5 keV in 17 | 27 Dec 00:42 to 00:54 (file times) | not known; not in the plan | without them 24.6 instead of 24.9, 13.0 instead of 11.9, 18.0 instead of 18.5, 19.4 instead of 20.5, 7.5 instead of 9.1 per cent beyond two errors | Sec. IV; Table VII; below | 128 |
| 14 | Comparison inside nuclear physics and among stars run and left out | 27 Dec 03:19 (dated note) | the pooled result | nuclei 14.8 against 16.1 per cent, stars 13.5 against 12.2 | here only | 102 |
| 15 | Two more tests run and left out: a bound on the growth of pulsar orbits, half-lives against mean lives inside ENSDF | run 27 Dec 01:05 and 01:18, left out 02:53 to 03:04 (file times, log) | 37 pulsars, 19 usable, two known exceptions and a third at 3.6 errors, below the bar; 893 of 983 levels agree | neither gives a scaled two-sided difference | Sec. II | 41, 83 |

**Liquids, crystals and other relations outside the main comparison**

| No. | What we decided | When (UTC), and how we know | What we had seen | What it did | In the paper | Rows |
|---|---|---|---|---|---|---|
| 16 | Six relations (21, 25 to 27, 29, 30) had been computed by two programs on one archive; the first program was kept | 27 Dec 02:53 to 03:04 (log) | both results | beyond two errors 46, 33, 48, 74, 13, 52 per cent; second program 23, 13, 14, 43, 11, 48. Mean of the 13 relations 43, with the second program 34 | abstract; Table III; Sec. IV | 4, 12, 28, 48, 84 to 91, 153 |
| 17 | Error of fitted slopes from the scatter alone, not the larger of two as planned | 27 Dec 00:36:24 for 21, 00:41:54 for 23 and 24 (file times of the first programs) | for 21 no result, for the others the order is uncertain; the reason is not on record | with independent errors of the points 11, 32 and 40 instead of 46, 37 and 48 per cent in 21, 23, 24 | Table III | 93 |
| 18 | Allowances of the first run undone in 22, 31 and 32, and five rows returned in 31 | made by 27 Dec 01:13 (file time), undone 02:53 to 03:04 (log) | four failures in 31 before, two after | beyond two errors 30 instead of 24 of 53, 42 of 115 instead of 27 of 115 (planned errors) or 15 of 110 (as first reported), 4 instead of 3 of 11 | Tables III, VII | 49, 52, 94 to 96 |
| 19 | Differences of logarithms above 2 set aside in 22, 23, 24 and 29 only | 27 Dec 00:58 (file time); 28 Dec | the large differences | four cases out, 14 stay in 25, 27 and 34; three of the first eight had been our misreading and came back | Tables II, III | 34, 134 |
| 20 | Other choices: 1993 as first year in 37; both glaciers with suspected slips kept in 36; reactions with one paper on a side kept in 34; fits with an error above 12 per cent left out in 27; 33 and 34 added | 27 Dec 00:46 to 05:04 (file times, log) | in 27 and 37 the order is not known, in the others the results | 37: 98 pairs instead of 119, 68 per cent point 1.45 instead of 1.26; 36: 18 instead of 17 per cent; 34: 53 instead of 40; 27: 74 instead of 65 | Table III | 40, 44, 50, 57, 112, 143 to 146 |

**The recorded forecasts**

| No. | What we decided | When (UTC), and how we know | What we had seen | What it did | In the paper | Rows |
|---|---|---|---|---|---|---|
| 21 | 28 forecasts sorted into 15 met, 9 missed, 4 set aside | 27 Dec 04:10 (log) | all outcomes | our count of tests. Not in it: values to be measured again (tungsten, curium, iron, ethanol, cyclohexane and others), the amine solution, the two stars | Table VIII; Sec. V | 109, 152 |
| 22 | Two outcomes read again by their written rule | first reports 01:47 and 02:06, changed 27 Dec 04:10 (log) | the outcomes | plastic crystals: "confirmed" became missed. Glaciers: the first report had 10 glaciers, −0.24 ± 0.11, 2.1 standard errors; it left out one with a negative winter balance. The rule gives 11, −0.254 ± 0.162, 1.6: missed in both parts | Table VIII | 18, 55 |
| 23 | Nine missed | rules 27 Dec 00:46 to 01:29 (check sums, date lines) | the pattern on the first half, or on all old objects | on corrected data 0.52 instead of 0.48 for proton capture and 0.033 instead of 0.028 for weak capture lines; no outcome changes. For the two on heavy-ion beams and weak lines the plan had asked for 0.05; 0.0125 was set before the tests, because four were made. At 0.05 the weak lines would have passed | Table VIII | 20, 22, 23, 26, 36, 42, 43, 147 to 149 |
| 24 | Four set aside or not scored | 27 Dec 00:59 to 01:47 (check sum, date lines) | salts: single values of the second half; red-clump stars: the result | two of the four had met their written rule | Table VIII | 35, 37, 67, 75 |
| 25 | Sky pattern of parallaxes tried five times | 27 Dec 01:29 to 01:47 (date lines) | found at about the 60th look at 25,734 giants | missed, met, set aside, met, not scored; the first miss stays a miss | Table VIII | 64, 66, 72, 150, 151 |
| 26 | Eight papers of flow calorimetry put together as a group | not known; no part of the forecast | the names behind the excess | 24 of 24 sets, against 11 of 12 in the forecast itself | Sec. V | 3, 15, 117 |
| 27 | Contrasts found by looking: forbidden X-ray lines, hot stars, 26 bright systems | 27 Dec 01:10 to 01:57 (file times) | the lists of failures | exploratory; for the X-ray lines the base was changed from lines in loops (9.8 against 2.6 per cent) to all lines (now 11 against 3.3) | Sec. V | 45, 70, 77 |

**The checks without a two-sided difference**

| No. | What we decided | When (UTC), and how we know | What we had seen | What it did | In the paper | Rows |
|---|---|---|---|---|---|---|
| 28 | (i) Limit of 0.15 on the logarithm; colour classes; error of the eccentricity | 27 Dec 04:01 to 04:54 (log) | the counts and the excess of hot stars | 192 beyond four errors, 182 with the limit; 487, 201, 112 before the error was included | Secs. III, V | 107, 111, 125 |
| 29 | (ii) Error and limits revised | 27 Dec 01:20:03 (check sum) | 1,680 sets of the first half | 43 of 2,548 and 144 of 893; the count under the first rule is not on record | Sec. III | 58, 59 |
| 30 | (iii) Spins of 3/2 added, counted beyond three errors; correction for finite temperature in 35 | 27 Dec 01:46 to 01:47 (file time, first report); when three errors became the limit is not known, the first report names two beyond five | the values, while collecting them | 3 of 46 instead of 2 of 44; 35: median 5 instead of 12 per cent, 12 instead of 11 of 21 beyond two errors | Sec. III; Table III | 65, 73, 74 |
| 31 | (v) Distance from a power of ten | 28 Dec 21:29 to 22:05 (log) | 13, not 14, within 12 per cent | the limit had been widened to 13 per cent to keep the fourteenth; taken back in this version | Sec. III | 135 |
| 32 | (iv) Range of colour and period for the cosine | 27 Dec 01:27:47 (date line) | 0.078 ± 0.016 there on the first half | 0.044 ± 0.016 on the second, 2.7 standard errors; a preferred direction would have needed four on both | Sec. III; Table VIII | 63 |

**Examples and proposals**

| No. | What we decided | When (UTC), and how we know | What we had seen | What it did | In the paper | Rows |
|---|---|---|---|---|---|---|
| 33 | Eight examples of Table IX; bands of year and energy for beta decay | 27 Dec 00:51 to 04:14 (check sum, log) | all large differences; nine claims had been tested by a second analysis, one fell | examples, no rate of error | Sec. VI; Table IX | 25, 46, 78 |
| 34 | Amine solution: 98 ± 6 J/(mol K), to be given up above 112 | 27 Dec 01:36:32 (check sum) | the value of 2007; not the paper of 2023, by our own word | 104.9: outside the range, below the limit. Our first report called it confirmed | Sec. VI | 53, 68, 69 |
| 35 | Heptane: a fall of 2 to 4 J/(mol K), refuted above 7 | 27 Dec 03:09 to 03:19 (log) | the printed value | before: 221.1 ± 1.0 at 20 MPa, refuted below 217. The criterion changed: with the published starting value of 224.1 a fall above 7 means an end value below 217.1, but a new measurement can also move the starting value | Sec. VI | 101 |
| 36 | HD 30339 for 17 January 2027 | 27 Dec 01:14 to 05:04 (file times, log) | the conflict of the two amplitudes; the dates came from the fit | a second calculation knew the expected result; the 2002 orbit at 18 h was first given as 12, now 19.4 km/s | Appendix | 54, 76, 80, 113 |
| 37 | HD 176865: four dates in 2027 | 27 Dec 01:57 to 05:04 (file times, log) | both amplitudes from all spectra | halves compared afterwards; one spectrum was first said to decide, now only after the recovery of an injected companion | Appendix | 79, 108, 114 |

How the variants are computed: `build_history.py` forms counts from the downloads under the first rules (`input/history_counts.tsv`, `input/history_weak_lines.tsv`; counts only, no rows), `checks.py` turns them into the differences and intervals (entry `history` of `out/checks.json`). For 12 and 13 alike the first cut of 15 degrees is put on the first, approximate error of the angle in 12; the pulls use the errors of the paper. With the first errors as well, 9 has 29,772 instead of 29,078 of 96,014 beyond two errors and 12 has 3,661 instead of 3,648 of 6,097. The 74 eclipsing entries enter with the shares of the first report, 23 and 9.5 per cent.

## Licences and credits
Two licences hold in this package, and some data keep the terms of their owners.
1. **Our text, programs and results** (everything outside `input/`): Creative Commons Attribution 4.0 International, CC BY 4.0, https://creativecommons.org/licenses/by/4.0/
2. **Rows of Gaia** (everything in `input/gaia/`): Contains data of ESA's mission Gaia, processed by the DPAC, distributed under CC BY-NC 3.0 IGO; credit: ESA, Gaia DPAC. Not for commercial use without ESA's permission. Creative Commons Attribution-NonCommercial 3.0 IGO, https://creativecommons.org/licenses/by-nc/3.0/igo/ See `input/gaia/LICENSE-GAIA.txt`.
3. **Other files in `input/`**: our selection and arithmetic under CC BY 4.0, the values themselves under the terms of the source.

| Files | Source and terms |
|---|---|
| `C_*`, `D_*`, `M_*` (not `M_magnets`), `P_flow`, `P_heptane` | ThermoML archive, National Institute of Standards and Technology (NIST), doi:10.18434/mds2-2422, terms https://www.nist.gov/open/license. The data were changed by the author, 2026-12: selected, converted, fitted, and differences formed |
| `A_alpha`, `A_branching`, `A_energy`, `A_lifetime`, `P_capture`, `P_identical`, `P_keys`, `P_lifetimes` | Evaluated Nuclear Structure Data File, National Nuclear Data Center, archive of 7 December 2026; use with acknowledgement, free of charge |
| `A_masses` | AME2020, Chin. Phys. C 45, 030002, CC BY 3.0 |
| `A_coupling`, `A_rankone` | Particle Data Group 2026, CC BY 4.0 |
| `X_optics` | refractiveindex.info, CC0 |
| `S_glaciers`, `P_glaciers` | World Glacier Monitoring Service, doi:10.5904/wgms-fog-2026-02-10, CC BY 4.0 |
| `S_gauges` | our trends from data of the Permanent Service for Mean Sea Level and of the Nevada Geodetic Laboratory (GPS) |
| `S_asteroids` | SsODNet, LTE (IMCCE), Paris; ten rows (`Tanga+2026`) from Table 3 of arXiv:2612.04628, because the data base held them 10^10 times too large on 27 December 2026 |
| `pulsars_ATNF.tsv` | ATNF Pulsar Catalogue 2.9.0, CSIRO, BSD 3-Clause, notice in `input/LICENSE-ATNF.txt` |
| `M_magnets`, `X_magnets_bound`, `A_m1`, `P_newmasses` | single values quoted from papers; the paper of each value is in `input/SOURCES_typed_values.tsv` and in the last column of `P_newmasses.tsv`; most lifetimes of `A_m1` were read in the abstract or in a later table that quotes them. Some wavelengths behind `A_m1`: NIST Atomic Spectra Database; the two argon lines among them (Ar X, Ar XIV) were measured by I. Draganić and others, Phys. Rev. Lett. 91, 183001 (2003) |

## NOT INCLUDED, and how to get it
| What is missing | Source | Used for | How to get it |
|---|---|---|---|
| `A_xray` 701 rows, `P_xraylines` 1,404, `P_loops` 701 | NIST X-ray Transition Energies, SRD 128, https://physics.nist.gov/PhysRefData/XrayTrans/ | relation 3; tin and tungsten in Table IX; forbidden against allowed lines, Sec. V | `python fetch.py xray` (tried on the pages saved on 27 December 2026: the same rows) |
| `S_pulsars` 158, `V_hobbs` | Hobbs et al. 2004, MNRAS 353, 1311; VizieR J/MNRAS/353/1311 | relation 18, side of timing | `python fetch.py pulsars` (tried: the same rows) |
| `S_orbit_keeps` 895 | catalogue SB9, Pourbaix et al. 2004; VizieR B/sb9 | relation 19, old orbits | `python fetch.py sb9` (tried on the pages saved on 27 December 2026: the same rows) |
| `A_be2` 173 | Pritychenko et al. 2016, table of B(E2) values, arXiv:1312.5975 (source files) | relation 1 | read with `first_run/ATOMS/code/be2_parse.py`, `r2_run.py`, then `build.py` (function `be2`) |
| `M_minerals` 3,209 | Handbook of Mineralogy, https://handbookofmineralogy.org | relation 8 | `first_run/MATTER/code/fetch_hom.sh`, `hom_parse.py`, `s1.py`, `s1_final.py`, then `second_reading/minerals.py` |
| `C_kinetics` 34 | NIST Chemical Kinetics Database, SRD 17; polynomials of A. Burcat; Active Thermochemical Tables 1.220 | relation 34 | `first_run/CHEMISTRY/code/05_fetch_kinetics.py`, `05b_…`, `06_…`, `r9_kinetics.py` |
| `A_kratzer` 536 | NIST Chemistry WebBook, SRD 69, constants of diatomic molecules | check (v) of Sec. III | `first_run/ATOMS/code/fetch_wb.py`, `hh_parse.py`, `r5_run.py` |
| rows into which a WebBook heat entered: 404 of 413 in `M_evaporation`, 108 of 176 in `M_sublimation`, 17 of 318 in `M_triple_H`, 48 of 506 in `M_freezing`; 161 melting points in `M_triple_p` (last column blank, the rows are here) | NIST Chemistry WebBook, SRD 69, phase-change data | relations 23, 24, 26, 27 | `first_run/MATTER/code/fetch_webbook.py`, `wbparse.py`, `e2345.py`, `e45.py`, `e6.py` |
| `V_cobalt` 2 | ILThermo, SRD 147 | two cobalt liquids in Table IX | `first_run/MATTER/code/fetch_ilt.py`, `ilt.py` |

`fetch.py` writes to `input/fetched/`; run `run_all.sh` again afterwards. A relation counts as recomputed as soon as all its rows are there. The terms of the owners hold for what you fetch.

What the missing rows do to the main result (beyond two nominal errors, cross-checks minus repeats): +1.0 points with all 14 and 6 relations, as printed; −0.8 when just the X-ray loops and the mineral densities are left out (relations 3 and 8; 12 and 6 remain); −3.7 with only the relations whose rows are in this package (11 and 4). All lie inside the printed interval, −5.9 to +8.5. `checks.py` prints the three.

## What the command recomputes
- all columns of Tables II and III for the relations whose rows are here; Tables IV to VI and X; the rows of this census in Table I (for relations 1, 3, 8, 18, 19, 23, 24, 26 and 27 from the shares in `reference/summaries.json`); the numbers of Table IX that follow by arithmetic from printed values, except tin, tungsten and the cobalt liquids; Figs. 1 and 2
- the one-sided checks and offsets of Sec. III (not check (v) and the light minerals), the percentiles and counts of Secs. II and IV, the interval with relations that share objects drawn as families
- six of the 28 outcomes of Table VIII (signs of the 14 tabulated parent-mass shifts, second half of the beta decays, proton capture, glaciers, flow calorimetry, arguments of periastron), the contrast of hot and cool stars, both fits for compressibility with random intercepts for density paper, first-author name and liquid: the restricted fit (|100d| < 15, 371 rows) and the fit with all 379 rows
- the Kepler fit of HD 30339 with its velocities by hour, the two-spectrum fit of HD 176865 with its dates, approximate altitudes of both stars

The texts of Tables VII to IX (rules, wording, status) are typed, not computed.

## What it does not recompute, whatever is fetched
- The steps before `input/`. Inputs include prepared residuals, nominal scales where available, and supporting quantities; reconstructing some residuals requires the upstream records. `build.py` and `build_extra.py` form the inputs from the files listed in `first_run/PROVENANCE.tsv`: 'download' is a file of the named archive, 'intermediate' was made by the program named there, which is included in `first_run/`. The corrected intermediates come from `second_reading/run.py`, with their check sums in `second_reading/PROVENANCE.tsv`.
- The angles of relation 13 (their vectors are upstream), the calculated side of relation 7, the moon side of relation 20 and, for relations 21 to 37, the fits, slopes, extrapolations and pairings: they are those of the first run, but for three systems of relation 22 (`second_reading/sound_differences.py`).
- 22 of the 28 outcomes (`first_run/SEALS.tsv`; six of them were worked out again with `first_run/seals_matter.py`, which needs the intermediates). They are the outcomes of the first run. Three of them rest on inputs that were corrected later; worked out again with the corrected rows they give: weak lines in neutron capture 49 of 119 and p = 0.033 instead of 50 of 122 and 0.028; lifetimes from heavy-ion beams p = 0.14 (91 levels instead of 96); L1 edges p = 0.004 and 0.19 as before. A further test, lifetimes after proton capture, is recomputed by `checks.py`: p = 0.52 instead of the 0.48 in `SEALS.tsv`. No outcome changes its group.
- The number of looks (more than 450) and of candidate relations (125), the separation of spectra for those 26 systems as a group and its check on nine double-lined systems, the estimate 98 ± 6 J/(mol K) for the amine solution. The number 104.9 beside it is our interpolation between two measured mass fractions (`values.py`), not a measured value; it lies above the estimate.

## Files
| File | Content |
|---|---|
| `relations.py` | the 37 two-sided relations: name, tie, kind, plan in which the relation stood, origin of the errors, unit, exceptions of the error scale; the relations with missing rows |
| `census.py` | statistics per relation → `out/table.json`, `out/census.txt`; for a relation with a part of its rows also `out/partial.json` |
| `checks.py` | cross-checks against repeats, power, sensitivity, ties, one-sided checks, patterns, offsets → `out/checks.json`, `out/sensitivity.tsv` |
| `separate.py`, `values.py` | HD 176865, HD 30339, Table IX → `out/separate.json`, `out/values.json` |
| `tables.py`, `figures.py` | tables with computed numbers, both figures |
| `compare.py` | compares the run with `reference/`; error code 1 when something recomputed differs |
| `fetch.py` | fetches the rows of relations 3, 18 and 19 from their owners |
| `build.py`, `build_extra.py` | make `input/`; corrections of the second reading are marked CORRECTED |
| `build_history.py` | counts under rules that were written or used before the final ones → `input/history_counts.tsv`, `input/history_weak_lines.tsv` |
| `DECISIONS.tsv` | every choice with its time, what had been seen, its effect and its place in the paper |
| `second_reading/` | programs that correct the intermediates of the first run (relations 2, 7, 8, 15, 16, 17, 22), each with its rule and reason at the head; the judged sample of rows still misread and its draw |
| `seeds.json` | state of the random generator at the start of each relation |
| `reference/` | results with all rows, as printed: statistics per relation, shares beyond z under each rule, curves of Fig. 1a, tables, figures; no rows of the missing sources |
| `first_run/` | programs, method texts, dated forecasts, `SEALS.tsv` (all 28 with outcome and grouping), `SEAL_RULES.tsv` (criteria and available outcomes, including later reconstructions), `RECEIPTS.tsv` (check sums, tested by `python first_run/receipts.py`), `PROVENANCE.tsv` |

`input/<KEY>.tsv`, one row per comparison: object, cluster, d, error of d from the printed errors (`s`), a second error (`s2`: enlargements of the first run; for relations 9, 12 and 13 the error of an earlier version), two supporting columns `a` and `b`, one further variable `x` (for relation 21, `M_compress`: name of the first author of the density paper). `A_` nuclei, atoms, particles; `M_`, `C_` liquids, crystals, mixtures, reactions; `S_` stars and Earth; `D_` the second program; `T_` the transverse residuals and ratios used for relations 12 and 13 in an earlier version, with covariances; `X_` one-sided checks (with source identifiers); `P_`, `V_` patterns, keys, single values.

Exceptions:
- `s` is missing for 2,111 rows of relation 8, 24 of relation 5 (`A_masses`) and 221 of relation 19. The molecular constants of check (v) have no printed errors at all.
- Relation 5 (`A_masses`) holds the values of AME2020 in the units of its Table I: mass doublets in µu (the absolute ones, written `…−u`, included), mass triplets, reaction and decay energies in keV. The class in `x` does not name the unit. Within a row d, s, s2, a and b share one unit, so d/s is right; never average d or s over rows. The paper gives no median, scatter or typical error for this relation.
- Relations 12 and 13: d is a signed angle between two directions, not a difference. In `S_central` the two columns are the components across and along the joining line, d = atan2(first, second). In `S_third_law` they are the magnitudes of the two accelerations; the vectors that give d are not in the file.
- `P_lifetimes`: `kind` T is a printed half-life, W a half-life computed from a total level width, ħ ln 2 / Γ. Values our rules flagged as adopted or as partial widths are left out.
- Relation 1 (`A_be2`): level energy and conversion coefficient come from ENSDF, not from the paper of Pritychenko; above 500 keV a missing coefficient is taken as zero. Mean lives are in ps. Measurements that the evaluators excluded are kept, superseded ones are left out.
- `X_optics`: `x` says whether the set gives any absorption; where it gives none we took zero.

Definitions: use d as supplied. Usually d = a − b or ln(a/b), up to rounding. In 10 wrap a − b by whole cycles; for 12 and 13 see above. In 21, 23 and 24 we take medians of log ratios, in 28 a median of within-temperature differences, not differences of the two summary columns. In 29 d = ln(b/a), in 34 d = ln(10)(a − b), in 35 the log ratio uses a temperature corrected for the fitting range, not the uncorrected a. Further: q68, q95 = 68.27 and 95.45 per cent points of |d|/s; S = 1.4826 median |d − median d|. Ranges from drawing whole clusters 1000 times (300 for the two largest files), groups of relations 60000 times, seeds fixed.

## Read against the sources
On 28 December 2026 the key of every source was read again, with rules checked over whole archives and samples of rows compared with the raw records; not every row was compared with its original article. In this rereading we changed rows on the evidence of their source, not for disagreement alone; some checks were set off by extreme rows. Before it we had set aside some large differences of logarithms as suspected slips (Table III). A suspected slip of an archive stays in as printed unless the original article proves it. The records in `first_run/` are dated and unchanged; what differs from them is this list. The last column is the change of the main difference (cross-checks minus repeats, beyond two errors) when only this correction is made; the start is +0.48 points, all together give +1.03. The rules for relations 2 and 15 to 17 read notes, and some notes escape them: "Rows still misread" below says how many.

| Relation | What the census did before the source rereading | What holds now | Share beyond two errors, before and after | Change of the main difference |
|---|---|---|---|---|
| 2 | took levels whose energy the source derives from alpha energies, the decay set itself or the adopted set of the nucleus | left out where our rules flagged it, also where gamma rays entered beside alpha energies; 902 instead of 1,184 rows | 1.9 → 2.2 | +0.03 |
| 3 | skipped nine elements (Pm, Np, Pu, Am, Cm, Bk, Cf, Es, Fm), which NIST delivers in a shorter layout; counted an unresolved pair of edges as a splitting of zero; for Th and U used line energies that are differences of electron binding energies | the nine read, one isotope each; such edges and lines left out (references 61, 62, 64 to 67, 70 to 72, 74, 78 and 79 of the data base); 701 loops as before, 27 replaced | 24.4 → 23.3 | −0.08 |
| 7 | typed 2.0 instead of 0.2 ms for the error of Fe XIV 17.0; took an extrapolated value of Fe X for a measurement; exchanged two laboratories for Cl XIII; used 0.0082 instead of 0.0095 ms for Ar XIV; used a value of Co XI that its authors replaced | corrected; 23 rows instead of 24 | 25 → 30 | +0.39 |
| 8 | in four sheets averaged a number that is no density (autunite, chekhovichite, johillerite, holtite); read two errors wrongly (thorutite, isolueshite) and missed that of chekhovichite | corrected; 1,098 instead of 1,096 rows with an error | 33.6 → 33.6 | 0.00 |
| 10 | took the first entry of the published correlations for the period; it belongs to the mean velocity | right entry; under the limit on the error of the first eclipse time three rows leave and one enters | 15.2 → 15.2 | 0.00 |
| 15 | took intensities that a note marks as adopted; read only the flag in column 77 of a record, although one flag in three stands on a continuation line | left out where our rules flagged it, all flags read; 2,693 instead of 2,825 rows | 18.1 → 18.5 | −0.07 |
| 16 | took values that a note marks as adopted for measurements; took partial widths for total ones; matched levels in a window without upper limit | left out where our rules flagged it; window at most 5 keV, and no match if a second adopted level lies within the error of the level; 2,265 instead of 2,922 pairs | 19.1 → 20.5 | −0.23 |
| 17 | took adopted gamma energies for measurements | left out where our rules flagged it; same limits; 47,411 instead of 48,300 pairs | 9.1 → 9.1 | −0.01 |
| 19 | took Gaia orbits with two velocity curves, in which the listed amplitude may belong to either star (in three cases the old amplitude is much closer to that of the second star: 3104145904761393408, 1862134821261852416, 3976203211363075328) | all 41 comparisons of these 39 systems left out, as the dated addition of the first run had asked; 895 instead of 936 rows | 21.1 → 20.6 | +0.08 |
| 20 | took ten masses of Gaia DR4 as the data base held them, 10^10 times too large | Table 3 of arXiv:2612.04628, 1 solar mass = 1.98841e30 kg | 27.2 → 24.5 | +0.45 |
| 22 | took differences from a reference liquid for speeds of sound and set them aside as slips | three systems converted with the pure liquids of the same papers; potassium chloride in water stays out, its record gives no speed for water; 53 instead of 50 rows | 54 → 57 | not in it |

By the rules for ENSDF 5,095 half-lives, 6,293 gamma energies and 1,378 intensities of the archive count as adopted, 2,198 half-life fields hold a partial width, and 398 alpha lines feed a level whose energy came from alpha energies; these are counts of the program, not checked one by one, and many of the values were not in our rows before. `second_reading/ensdf_notes.py` states the rules; when run it writes `marked.tsv` with every value and its note. The rule on a second adopted level was added after the first look at 65Fe; it uses energies only, not the lifetimes, and takes out 24 pairs of relation 16 and 3 of 17.

**Rows still misread.** After the rules were frozen we drew random rows of the four relations (seeds 20270117 + 10 × relation, plus 1 for the rows left out) and judged each at the raw records of ENSDF: does the source show that both values are determinations of their own, or, for a row left out, that it should have stayed? The selection was not changed after this draw. We corrected the bound afterwards (row 12 of the table of decisions) and count undecided rows as wrong. Every row with its verdict stands in `second_reading/residual_sample.tsv`; `second_reading/residual_draw.py` repeats the draw, `checks.py` computes the table. The limits are 95 per cent (Clopper and Pearson).

| Relation | Kept: rows, sample, wrong, undecided | Share, limits (per cent) | Left out: rows, sample, wrong, undecided | Share, limits (per cent) | Share beyond two errors: printed, and lowest to highest |
|---|---|---|---|---|---|
| 2 | 902, 60, 2, 1 | 5.0 (1.0 to 13.9) | 282, 40, 2, 0 | 5.0 (0.6 to 16.9) | 2.2, 2.1 to 2.8 |
| 15 | 2,693, 80, 3, 0 | 3.8 (0.8 to 10.6) | 132, 40, 4, 0 | 10 (2.8 to 23.7) | 18.5, 18.3 to 21.1 |
| 16 | 2,265, 80, 2, 2 | 5.0 (1.4 to 12.3) | 657, 40, 7, 0 | 17.5 (7.3 to 32.8) | 20.5, 18.7 to 26.8 |
| 17 | 47,411, 80, 0, 1 | 1.3 (0.03 to 6.8) | 889, 40, 0, 1 | 2.5 (0.06 to 13.2) | 9.1, 9.1 to 9.9 |

All eleven doubtful rows among those kept lie within two errors. We assume that this holds for all rows wrongly kept; it is an assumption, not a theorem: a value copied from a third source can disagree. Taking a share f of such rows out then raises a share p beyond two errors to p/(1 − f). For the highest share, restore only distant rows up to the smaller of their available count and the limit on all returns. For the lowest, take none out and restore only close rows up to the analogous limit. With every share anywhere between zero and its upper limit the main difference lies between −0.59 and +1.42 points (rounded outwards) instead of +1.0; with the shares as observed it would be +0.5. These are separate limits, not a joint 95 per cent confidence statement. Without relation 2 it is +2.2 (−4.5 to +9.5), without 15 to 17 +0.9 (−8.8 to +12.7), without all four +2.1 (−7.5 to +13.7). The misread rows do not carry the conclusion. What we met and did not change: 36 rows of relation 15 whose two decay sets print the same two intensities (three of them in the sample: 177Hf twice, 114Te); rows of 234U from 234Pa left out because a word rule of the first run stumbled over a note; broad levels of light nuclei left out because they lie more than 5 keV apart (16O, 12N, 11B, 12B). A second reader drew and judged a sample of his own before he saw ours; with his shares the difference stays inside the range above. He named two more rows of relation 17: 158Gd 1265.5 keV, a gamma energy from level differences, and 170Er 78.6 keV, perhaps a rounded one. Three of the 160 rows left out had been discussed in our own reviews before the draw (column `discussed_before`).

**Choices made while reading the sources, with their effect.** Shares are per cent beyond two errors unless another number is named.
- Limits on the error. Relation 1 uses errors up to 60 per cent, 4 up to 70, 15 and 16 up to 50, 17 up to 0.5 keV. These limits were not in the plan. Without the limit: 1, 24.6 instead of 24.9; 4, 13.0 instead of 11.9; 15, 18.0 instead of 18.5; 16, 19.4 instead of 20.5; 17, 58,565 pairs and 7.5 instead of 9.1. For fitted slopes and heats the limits are 10 per cent in 21, 23 and 24, 5 in 22 and 12 in 27; without them 21 has 388 instead of 379 rows, still 46 per cent; 22 to 24 do not change; 27 has 792 rows and 65 per cent instead of 506 and 74. In 23 and 24 the correction for the temperature must also stay below a quarter of the heat; without that 23 has 418 instead of 413 rows, 37 per cent as before.
- Relation 1 keeps measurements that the evaluators marked as excluded; without them 24.6 and q68 1.57 instead of 1.71.
- Relation 2 keeps 71 rows in which the archive lists no gamma ray from the level and no note derives its energy from alpha lines.
- Relation 3: 156 of the 701 loops pass through an absorption edge; without them 19.8 instead of 23.3. The source does not say whether its errors are one standard error; for the re-scaled values of 1967 they may be probable errors.
- Relation 6: the 257 rows are not 257 independent tests; in a square of four channels all four rows give the same number. The clusters allow for it.
- Relation 8: for a range or list of densities the middle is taken; 416 of the counted densities are the Handbook editors' own, without them 33 instead of 34. Sheets that call their sample impure, altered, metamict or porous stay in.
- Relations 9 to 13 and check (i) use the main tables of Gaia DR4, not the supplementary ones; with those, check (i) has 167,787 stars and 475, 206 and 117 excesses instead of 449, 192 and 108.
- Relation 9: the parallaxes are corrected by the archive's own estimate of their bias. With the printed ones 24.9 instead of 4.5 per cent of the sample lie beyond two errors.
- Relation 10: the two periods may differ by 2 per cent, and s leaves out the error of the period over the orbits between the two epochs; with it q95 is 3.14 instead of 3.10.
- Relations 12 and 13 keep 21 pairs with an impossible total mass in the archive's own column (above 50 suns); without them q95 of 12 is 3.86 instead of 4.51.
- Relation 14 does not apply the archive's gravitational and convective shifts, about 0.5 km/s against a typical error of 27; the shares do not change.
- Relation 16: half-lives given as widths in MeV are skipped; with them two pairs more. A whole data set is left out when a general note calls its values derived.
- Relations 15 to 17 keep data sets whose notes give statistical errors only.
- Relation 20 keeps 22 rows that repeat another row, mostly two editions of one ephemeris; without them 25 instead of 24.
- Relations 21, 23, 24 and other fitted slopes: the errors printed for the single points do not enter. If they were independent, the shares would be 11 instead of 46 (21), 32 instead of 37 (23) and 40 instead of 48 (24). They are largely common to a series, so the truth lies between. `first_run/MATTER/METHOD.md` announces the larger of both errors; the programs use the fit alone, from the first one on.
- Relations 23, 24, 26 and 27: errors printed by the WebBook are taken as standard errors, its pages do not define them. Heats without an error get 0.4 per cent plus 0.05 kJ/mol from us, heats of fusion 0.5 kJ/mol.
- Relations 22, 23, 24 and 29 set aside differences of logarithms above 2, relations 25, 27 and 34 keep them. Without them q95 is 9.4 instead of 10.0 in 25, 21.7 instead of 25.0 in 27, 9.0 instead of 25.4 in 34.
- Relation 28 holds one heat capacity integrated from sound speeds (10.1016/j.jct.2009.12.002). In relation 29, `x` = 1 marks 11 rows whose conductivity and diffusivity come from one paper; without them 14 instead of 13.
- Relation 35 and check (iii): temperatures and fields are averages over axes or the middle of two papers. EuCd2Sb2 is listed twice with published temperatures of opposite sign; it fails with one and passes with the other.
- Relation 36 keeps Place and Argentière, whose archive entries we hold for slips; without both 17 instead of 18, q95 3.15 instead of 3.33. The glacier volume is turned into mass with 850 kg/m3.
- Relation 37 uses annual means from 1993 on (98 pairs) and not the owner's caution flag; without a start year 119 pairs, q68 1.26, q95 2.77.

**Extreme rows after the correction**: everything beyond a hundred errors, for ratios beyond a factor of ten, and in relation 14 the stars whose two speeds differ in sign or by more than a factor of ten and by more than three errors. All were looked up in the source; none is left that we know to be read wrongly.

| Relation | Rows | What they are |
|---|---|---|
| 2 | 221Fr from 225Ac, levels 410 and 497 keV (149 and 198 errors) | suspected slip of the archive: 5829.9 keV printed at three levels |
| 5 | 94Zr(n,γ), 110 errors | the evaluation itself doubts the value (mark F) |
| 8 | camaraite (144), askagenite-(Nd) (118) | the sheet says impure sample; weighed metamict, counted on a heated sample |
| 12 | 4520435147569120000 (266), 2042646730426377600 (157), 1756674235752663552 (149) | faulty solutions at the source: total masses of 14,508, 18,261 and 178,185 suns |
| 14 | L 788-34; GJ 3512, AP Col, LP 368-128, LP 666-9, LP 655-48, G 42-24 | the first a suspected slip; GJ 3512 has a known planet; the others not decided |
| 15 | 17 rows, largest 162Dy 1210 keV (43 errors) | the experiments disagree, mostly in a weak or doubtful line |
| 16 | 20 rows | 27Al 1015, 59Ni 2415, 56Fe 3123 keV: suspected slips; 88Sr 3585 keV: not decided; the others: the experiments disagree (28Si, 41K, 35Cl, 76Se, 44Ti, 58Ni, 37Cl, 52Cr, 83Zr, 36Cl, 31P, 60Ni) |
| 20 | 10 rows of Eugenia, Pulcova, Daphne, Antiope, Emma, Mathilde and Kalliope | single weak determinations, no power of ten |
| 21 | 1-ethyl-3-methylimidazolium ethyl sulfate, 10.1021/je700224j (136) | the compilers enlarged the errors of this paper sixfold, our error of the slope does not know that |
| 25 | methyl 3-aminobenzoate (328, factor 990) | suspected slip: pascals stored as kilopascals |
| 27 | butylmethylpyrrolidinium thiocyanate, a hydroxyethyl ammonium tetrafluoroborate (2), a hexyl ammonium bromide, an imidazolamine | not decided: very small heats of fusion or further transitions below melting |
| 34 | H + Br2 | suspected slip: 18.6 instead of about 186 kJ/mol |
| 34 | Cl + Br2, C2H3 + HCl, CH3 + NH3 | the papers disagree |
| check (v) | 14 of the 17 entries beyond a factor of five (T2, H2, CaO, AlF, CsH, CaH, GeF, KCl) | 13 within 12 per cent of a power of ten, one of CsH 12.7 per cent away: suspected lost exponents on the page |

Set aside before `input/`: one evaporation row (butyl 2,2-dimethylpropanoate, 5552 kJ/mol) and three rows of relation 29 (diffusivities of triglycerides with the wrong sign of the exponent).

## The dated forecasts
The first-run files preserve historical hypotheses, not current recommendations. In particular, `ATOMS/PREDICTIONS.md` predates the checks in Table IX. We do not regard a tin transcription error as established, assign a unique replacement energy to the tungsten line, count the superseded 1971 curium strength as independent confirmation, or identify the cause of the iron lifetime discrepancy. Use Table IX for the conclusions. The laboratory interpretation in `MATTER/PATTERNS.md` is also withdrawn.

The estimate for the amine solution (Sec. VI) is quoted from the report in which it was first written in `CHEMISTRY/AMINE_ESTIMATE.md`; what we expected before the second calculation of HD 30339, and what came out, stands in `SKY/HD30339_EXPECT.txt` and `SKY/HD30339_SECOND.txt`.
These are internal records with times from our own clock; nobody outside has certified them, and not all were blind. For 19 of the 28 a check sum with its time was kept, for eight a check sum in a list without single times (`first_run/SKY/FREEZE.txt`; the texts carry their own date line), for one (`CHEMISTRY` P1) only the dated text. `RECEIPTS.tsv` lists them. Later parts were added to some texts, so that a check sum covers the first bytes only; the number of bytes is given.
Redacted: in `first_run/MATTER/METHOD.md` two words that name a collaborator, in `first_run/CHEMISTRY/METHOD_R9.sha256` a folder path. The original check sum of the first is in `RECEIPTS.tsv`. All other texts are unchanged.
