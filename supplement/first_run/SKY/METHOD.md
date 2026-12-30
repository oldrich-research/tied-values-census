# METHOD, frozen before any two sides were compared (2026-12-27)
What was seen before the freeze: column names and descriptions, numbers of rows. No value of one side against the other.

## Common rules
- difference d = side 1 − side 2 (log ratio where the quantity is positive); stated error s = √(s1²+s2²), with the published correlations where one side is built from correlated parameters; pull p = d/s.
- reported per relation: N, median d, median p, robust scatter f = 1.4826·MAD(p), share |p| > 2, 3, 5 (Gauss: 4.6, 0.27, 0.00006 %).
- understated errors: widened pull P = (d − median d)/(s·max(1,f)). Failure = |P| ≥ 4 AND |d − median| ≥ 3 × robust scatter of d in objects of like stated error. For one-sided laws only the forbidden side counts, and the median is NOT subtracted.
- half split: sha256(decimal string of the object's number), first byte < 128 = LOOK half, else SEALED half. Patterns are searched on the LOOK half, written down with limits (SEAL file, sha256, time), then opened on the other half. Every pattern look is counted.
- pattern variables fixed beforehand: period, size of orbit in mas, parallax, brightness, colour, inclination, eccentricity, number of observations, epoch or length of overlap (relations 1–5); size, latitude, altitude range, temperature proxy (latitude and continentality), length and epoch of overlap, method (6); ecliptic latitude, spin period, data span (7); epoch, length, distance (8).

## R1 photocentre against velocity (Gaia DR4 nss_two_body_orbit, AstroSpectroSB1)
K_phot = 29.7847 km/s · (a0/ϖ) · sin i /((P/365.25 d)·√(1−e²)); d = ln(K_phot/K_spec). Stated error from a0, ϖ, i, K errors (e shared). Cuts: a0/σ ≥ 10, ϖ/σ ≥ 20, K/σ ≥ 10, 30° ≤ i ≤ 150°, σ_e < 0.1. Forbidden side d > 0.
Equality class: primary is a giant (M_G < 2.5 and BP−RP > 0.95, no extinction correction): a main-sequence companion then has < 1–3 % of the light, so d = 0 to −0.05 unless the companion is a giant too.
Not independent: P, e, ω, T are shared in the combined solution; amplitude a0 and K are separate observables (to be checked: does the archive reject combinations by amplitude? if so, state it). Independent: Orbital rows and SB1 rows of the same star that the archive did NOT combine, with periods equal within 3 σ and 2 %; ground-based K of SB9.
## R2 eclipse clock (vari_eclipsing_binary × SB1 rows that are not combined with the light curve)
Conjunction of the visible star behind the companion at ν+ω = 90°. Difference in phase to the nearest of the two eclipses; which one it is, is reported. Error with the full covariance (P,e,ω,T). Spacing of the eclipses gives e cos ω (exact Kepler equation, i = 90°) against e cos ω of the velocity orbit.
## R3 i = 90° for eclipsing stars whose astrometric orbit has the period of the eclipses (within 2 %)
d = |i − 90°| reduced by the geometric limit arcsin((R1+R2)/a) (≤ 5° for P > 20 d).
## R4 resolved pairs (ResolvedPairAcceleration, ResolvedPairJerk)
Angle θ between (acc_B − acc_A) and the vector from B to A; error from the acceleration errors; only pairs with θ error < 15°. Signed: positive when the relative acceleration is turned from the inward direction towards the sense of the orbital motion (sign of s × v). Third law: acc_A and acc_B antiparallel; mass share of B from the part along the line against that from the jerk.
## R5 nearest stars: d = rv_astrom − (rv_spect), corrections grav_shift, conv_shift as published. Single stars and components without strong acceleration apart.
## R6 glaciers: mean annual balance over the survey interval (all years present, or ≤ 10 % missing) against geodetic change × 850 ± 60 kg/m³ (or the published mass change) over the same years ±1. Series stated to be calibrated by the surveys are taken out or kept apart.
## R7 pulsars: (a) proper motions from timing against VLBI, both components; (b) |ẋ/x| ≤ 1.54e-16 · μ[mas/yr] · cot i (s⁻¹), with sin i of the Shapiro delay where measured.
## R8 tide-gauge pairs closer than 300 km, both with a GNSS station within 5 km: trend of the difference of annual means (common years ≥ 15) against difference of GNSS vertical speeds.
