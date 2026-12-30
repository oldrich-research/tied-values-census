# SEALED patterns (written before the test on half B and on new objects)
## P5 — heats of fusion of ionic crystals (relation R5, joint fit), sealed 2026-12-27 01:00Z
Found in half A (16 ionic crystals with >= 2 freezing lines, 49 molecular):
 a) share of crystals whose freezing lines miss the calorimetric heat by |d| > 0.35 (a factor 1.42): ionic 81 %, molecular 37 % (>= 4 lines: 78 % vs 21 %).
 b) in ionic crystals d falls with the published entropy of fusion S_cal/R: Spearman -0.72 (p = 0.002); in molecular crystals -0.12 (none). Meaning: the outlier is the published
    calorimetric heat (small ones too small, large ones too large), while the heat forced by the freezing lines keeps a normal entropy.
Test 1 (half B, single shot): rho(d, S_cal/R) < 0 for ionic crystals with one-sided p < 0.01; share |d| > 0.35 at least 60 % ionic and below 45 % molecular.
   Honest note: single half-B values had been on the screen in the listing of all crystals; only the statistics were not computed. Test 2 is the clean one.
Test 2 (new objects: ionic crystals with >= 3 neutral partners in ILThermo which are not in the ThermoML set; lines and heats not read so far, only names):
   share |d| > 0.35 at least 50 %; rho(d, S_cal/R) < 0 with one-sided p < 0.05; and where a second laboratory measured the heat (> 25 % away from the first), the lines side
   with the second value in at least 2 of 3 cases.
## P5m — method of the freezing line: seen on ALL ThermoML objects, therefore not sealed there
 on 91 crystals with a confirmed heat: visual lines ln(H_lines/H_true) median +0.30 (n = 20), DTA/DSC lines -0.07 (n = 41).
Test on new objects: crystals with a heat only in the NIST WebBook and exactly one usable line (never evaluated): median(d visual) - median(d DTA) > 0, one-sided Mann-Whitney p < 0.01.

## Outcomes (added after the tests, text above unchanged)
- Test 1 (half B): rho = -0.77, one-sided p = 0.0007; share |d|>0.35 ionic 71 %, molecular 17 %. PASSED (with the note above: B was not fully blind).
- Test 2 (new objects, run once 2026-12-27 01:07Z): only 6 new ionic crystals had >= 3 usable neutral partners. Share |d|>0.35 = 67 % (bar 50 %): met.
  rho = -0.37, one-sided p = 0.23 (bar 0.05): NOT met. Third criterion: only one discordant case with several laboratories (BMIM Cl, 18 against 25.4; lines 28.3 +- 3.5): not evaluable.
  Overall: NOT PASSED as sealed; direction as predicted, too few objects.

# P1 — relation R1, sealed 2026-12-27 01:09Z
Half A (44 liquids with s < 0.1): d = ln(kT density / kT acoustic) rises with the year of the oldest compression paper: Spearman +0.43 (p = 0.004, nine variables tried).
Test in half B (one shot): Spearman > 0 with one-sided p < 0.01.
Outcome P1: half B (46 liquids) Spearman +0.28, one-sided p = 0.029: NOT PASSED (bar 0.01).
