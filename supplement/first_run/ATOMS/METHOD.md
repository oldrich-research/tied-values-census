# METHOD — frozen before any two sides were compared (field ATOMS)
Written 2026-12-27 00:45 UTC. Up to here only parsing and counting of objects was done (code/*_build.py, *_parse.py, xray_count.py). Honest exceptions: AME prints its own deviation next to each value, and I know from the literature that single B(E2) values disagree.

## Common definitions
- d = side A - side B in the natural size of the relation (ln ratio, or keV/eV). σ = quadrature of both stated errors and of the bound on the correction. pull = d/σ.
- Class = subset with the same kind of data (named per relation). s = max(1, half width of the 16-84 % interval of the pulls of the class). S = 1.4826 x median |d - median d| of the class.
- **Failure:** |pull|/s >= 4 AND |d| >= 3 S. Everything below is scatter.
- Reported per relation: N, median d, median pull, S, s, share with |pull| > 2, 3, 5 of the stated errors.
- Understated errors: the raw shares are shown with stated errors, the failure bar uses s. When several measurements of one side exist: weighted mean, error scaled by the Birge ratio if > 1.
- Rows whose one side is derived from the other (evaluator's note, footnote, exact equality) are dropped by rule, not by looking at d. The number of suspicious near-zero pulls is reported as contamination.
- Halves: sha1 of the object name (nuclide, element, molecule, final state, AME item), first hex digit < 8 = half A. Patterns are searched on half A only, written to SEALED.md with sign and size, then tested once on half B and on objects not used before. The number of pattern variables tried is counted; bar on half A: two-sided p < 0.01 / number tried; on half B: p < 0.05 with the same sign.
- Chasing order for a failure: table/parse slip -> unit/definition -> missing correction -> one side wrong (third measurement decides) -> unexplained.

## R1 gamma branching, ENSDF of 2026-12-07
Level matched to an adopted level (<= max(1.5 keV, 3σ), next level at least twice as far), gammas to adopted gammas (<= max(1 keV, 3σ), no second within 2 keV). Dropped: multiply placed, uncertain (?), RI without error, notes that the intensity comes from adopted data, another decay, balance, or an unresolved line. d = ln[(I/I_ref)_A / (I/I_ref)_B], I_ref = strongest common line of the level. Class ISO: feeding by β-, EC/β+, IT, α, thermal (n,γ) (isotropic). Class BEAM: in-beam sets against ISO (angular distributions up to about 30 % not corrected; only for patterns). Independent count = levels, not pairs. Error floor 2 % per intensity.
Pattern variables: energy of the line relative to the reference; feeding type (EC against β-, capture against decay); level energy; crossover or cascade (summing).
A failure in which one set sees a different ratio for the same 'level' points to two levels.

## R2 E2 strength of 2+ -> 0+, table 1 of Pritychenko et al. 2016 (single measurements)
τ[ps] = 408.1 / (E[MeV]^5... ) written exactly: τ = 40.81e13 E[keV]^-5 / B(E2)up[e2b2] / (1+α), α from the paper's BrIcc table. STRENGTH = CE, CE*, EE, GG, muonic X rays. TIME = DC, PB, TCS, fast timing, RDM/RDDS/TRDM, DSAM/TDSA, RSM. IN-EL, Mössbauer, conversion and mixed methods dropped. Dropped too: 'Su' (superseded). Kept: values that the evaluators excluded ('Ex'), because discordant values must stay in. Per nucleus d = ln(τ_STRENGTH/τ_TIME). Error floor 2 % per measurement.
Pattern variables: τ, E, Z, A, method pairs, year, beam above barrier.

## R3 alpha energies against level energies, ENSDF alpha-decay sets
Per decay: q_i = Eα_i · M_parent/(M_parent-4.0015) + E_i, must be the same for all branches. d_i = q_i - q_ref, ref = branch with the largest Iα x 1/σ(Eα). Dropped by note: Eα computed from levels, deduced, calculated; and branches with |d| < 0.05 keV when Eα has two decimals are counted as contamination. Class = decay sets. σ includes both Eα errors (the calibration part cancels, so pulls should be below 1).
Pattern variables: level energy, intensity, Z, decade.

## R4 X-ray loops, NIST database 128, column 'Direct', blends dropped
For initial holes a,b and final holes c,c': [E(ac)-E(bc)] - [E(ac')-E(bc')] = 0. Main class: L2-L3 with reference c = K (Kα2, Kα1), c' = M1, M4, N1, N4, M2, M3, edges. Second class: L1-L3 from M4, M5, M2, M3, N. No correction for multiplets; closed and open shells are compared as pattern.
Pattern variables: open 3d/4d/4f/5d/5f shell, Z, which final hole, line width.

## R5 De = 4 Be^3/ωe^2, Huber & Herzberg via NIST WebBook
Only states with ωe and Be not in ( ); [ ] = v=0 value: Be from B0 + αe/2 when αe is given, otherwise dropped; De in [ ] accepted with an extra 3 %. σ: last digit ±1, subscript digit ±3, plus the bound 25 (B/ω)^2 x ... on the next Dunham term taken as 100 (B/ω)^2, plus 1 %. d = ln(De ωe^2 / 4Be^3). De quoted in ( ) dropped.
Pattern variables: Λ, multiplicity, hydride or not, excitation energy, reduced mass, ions.

## R6 coupling x branching loops, PDG 2026 measurement table
Γ_X(f) = [Γ_X B(f)] / B(f), X = ee, γγ or the feeding decay. Side B: only measurements whose footnote does not say reports [..] x, divide, calculated, using the product; no common paper on both sides. d(f) = ln Γ_X(f) - ln of the weighted mean over the other final states of the same parent. Class = parent and coupling with >= 3 final states.
Pattern variables: number of particles, neutral pions, kaons, electromagnetic share, experiment.

## R7 AME2020 table I
For input value x ± σ (σ x F) and adjusted x̂ ± σ̂: pull = (x - x̂)/sqrt(σ^2 - σ̂^2) for rows in the fit (independent of itself), (x - x̂)/sqrt(σ^2 + σ̂^2) for rows left out (U, B, C, F). 'o' (superseded) and D dropped. Class = reaction or decay type; mass doublets by laboratory. The quantity searched is the sign: median pull per class and the size median d in keV.
Pattern variables: class, year, laboratory type, size of Q.
