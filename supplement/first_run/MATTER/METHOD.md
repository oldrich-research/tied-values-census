# METHOD - broken equalities, field MATTER (frozen before any two sides are compared)

Main source: NIST ThermoML archive v2020-09-30 (doi 10.18434/mds2-2422): 11 923 papers, 128 858 (dataset, property) tables,
2.78 million MEASURED points with 95 % uncertainties and method labels. It stores what each paper measured, not recommended values,
so nothing is filled in with the relation under test. Values whose method label says they were derived from the other side
(e.g. enthalpy "Derived by Second law", "correlation gas chromatography", expansion "calculated") are excluded from the side they would copy.
Second source: NIST WebBook condensed-phase tables (method code C = calorimetric, with reference), ILThermo (ionic liquids, 2026-07 release) for new objects.

## Relations chosen (E = exact, how)
E1  sound against static compressibility, pure liquids: kT(static, slope of rho(p)) = 1/(rho w^2) + T a^2/(rho cp). Identity of thermodynamics; exact at zero frequency.
E1m same, binary liquid mixtures (cp mole-fraction mixed when not measured; cpE error 2 % carried).
E2  Clausius-Clapeyron at evaporation: calorimetric DvapH = R T^2 dlnp/dT * dZ.
E3  the same at sublimation.
E4  loop solid-liquid-gas: ln p(solid) = ln p(liquid) at the melting (triple) temperature; E5 slope part: DsubH - DvapH = DfusH(calorimetric) at Tm.
E6  limiting law of freezing point depression: -R ln x/(1/T-1/Tm) -> DfusH(calorimetric) as x -> 1 (Schroeder-van 't Hoff limit, Raoult's limiting law; pure solid phase).
E7  (d cp/d p)_T = -T (d2v/dT2)_p : cp measured under pressure against density.
E8  conductivity / (density * cp) = diffusivity measured separately.
E9  cpE = d HE / dT : excess heat capacity against heats of mixing at two or more temperatures.
A solid-state relation is added by a dated addendum below if a table with both sides measured can be had (candidates: melting line slope against DV/DS, transition slopes of barocaloric crystals).

## Definitions
delta = ln(side 1 / side 2) (E4: ln p_s/p_l at Tm; E7: (dcp/dp)/cp difference integrated over the pressure span, relative; E9: difference in J/K/mol).
- E1: every rho(T,p) dataset with >= 4 pressures and span >= 8 MPa is fitted alone with a Tait form (rho0 quadratic in T, B(T) quadratic, C free within 0.05-0.15);
  kT at p0 = 0.1 MPa for T inside its range. Sound datasets at 0.08-0.12 MPa. a = -dln(rho)/dT from all 0.1 MPa density datasets pooled (dataset-wise quadratic fits, median). cp: median of measured data interpolated in T (saturation cp = cp at 0.1 MPa).
  One delta per (density dataset, sound dataset) pair at the common temperature nearest 298 K and also at all common temperatures; object value = median over density papers of the median over sound papers.
- E2/E3: ln p(T) dataset-wise fit with fixed curvature DCp (Chickos: -(10.58+0.26 cp,l) and -(0.75+0.15 cp,s) J/K/mol; cp measured, else an atom-additive fit to the ThermoML heat capacities), slope at mean 1/T, only p < 60 kPa, range >= 12 K, >= 4 points.
  Gas imperfection by corresponding states (Tsonopoulos-Pitzer, Tc from Tb or 1.55 T(p=100 kPa)), 30 % of the correction carried as error. Calorimetric value moved to the mean T of the pressure data with the same DCp, 20 % of the shift carried as error.
- E4/E5: both pressure curves moved to Tm with the same formulas.
- E6: datasets with solvent-like component at x > 0.6; y = -R ln x/(1/T-1/Tm) extrapolated linearly in (1-x) to 0; >= 4 points in 0.6 < x < 0.985; Tm from the same dataset (else measured Tm, error 0.7 K).
- E7: cp datasets with >= 3 pressures and span >= 10 MPa; second derivative from the Tait surface.
- E8: at common temperature, density any paper. E9: HE at least at two temperatures 10 K apart, same composition grid by Redlich-Kister fit, x = 0.5.

## Pull and errors
stated sigma = half the 95 % value of the archive propagated (for slopes: the larger of the fit error and the error from independent-in-point uncertainties); between-dataset spread is taken as a check.
Honest error: sigma_h^2 = sigma_stated^2 + s^2, s = 1.4826 MAD of delta in the class after removing the median (class = relation, and if n >= 30 also chemical class/method).
Failure bar: |delta - 0| >= 4 sigma_h AND |delta| >= 3 s. A median of the whole class differing from 0 is reported as pattern, not as failure of single objects.

## Halves
objects are split by sha1(InChIKey string) parity: even = open half A (patterns are looked for here), odd = sealed half B. Tables of counts/median/scatter are given for both only after the pattern hypotheses from A are written down with their time (PATTERNS.md). New objects: ILThermo sets not in ThermoML, and mixtures (E1m).

## Pattern variables fixed now
log10 viscosity at the temperature (E1), instrument of the density (vibrating tube / piezometer / buoyancy), sound method and frequency when given, molar mass, ionic liquid or not, hydrogen-bonding (OH/NH), halogen, known vibrational relaxers, temperature, reduced temperature, publication year, laboratory (first author), distance of extrapolation.
Expected sign known beforehand (stated so that it cannot be sold as a surprise): slow relaxation makes MHz sound too fast -> kT(static) > kT(sound), delta > 0, growing with viscosity; uncorrected damping of a vibrating tube also gives delta > 0 with viscosity.

---
## Addendum 1 (2026-12-27 00:53Z, before any comparison of these two sides) - solids
S1  conservation of mass in a crystal: density weighed (pycnometer, flotation) against density counted (Z * formula mass / (N_A * cell volume) from X-rays).
Objects: all minerals of the Handbook of Mineralogy (sheet per mineral, D(meas.), D(calc.), cell, Z, formula, references). About 5600 sheets.
delta = ln(D_meas / D_calc). The theorem is one-sided for a pure crystal: pores, inclusions of light matter, vacancies and water make D_meas smaller; NOTHING but
a wrong formula, Z, cell or a heavy inclusion makes a sample heavier than its own atoms. Honest scatter s from the class (synthetic or ideal formula, D > 0).
Bar: |delta| >= 4 s_h and >= 3 s as before; excess (delta > 0) counted separately. D_calc is also recomputed by us from formula, Z and cell (third value) to find slips.
Halves by sha1(name) parity. Pattern variables fixed: contains H2O/OH, contains U or Th (metamict), density, main heavy element, crystal system, cell volume, mean atomic mass, year of last reference.

---
## Addendum 2 (2026-12-27 01:19Z, before any data set is tested) - second pass, optics
C1  causality and passivity (Kramers-Kronig): in every published n (and k) table or dispersion formula, the real part at each frequency is fixed by absorption:
    eps1(w) = 1 + (2/pi) P int w' eps2(w') / (w'^2 - w^2) dw', eps2 >= 0 everywhere.
    Inside the window of the data set eps2 is the published one (0 if the authors give no k); outside it is free but not negative.
    So eps1(x) - [window part] must lie in the cone 1 + c + sum_k rho_k/(y_k - x), rho_k >= 0, c >= 0, y_k outside the window (x = w^2). The best member is found by non-negative least squares.
    Objects: all n/nk data sets of refractiveindex.info (GitHub main, 2026-12), each traced there to its paper; formula data are evaluated only inside their stated range.
    delta_n = largest |n_published - n_causal| in the window after dropping the 3 % of points at either edge. sigma: smoothness of the table (third differences) or 0.001 for formulas when nothing is stated.
    Bar for a failure: delta_n >= 4 sigma, >= 3 class scatters, and >= 0.01. A flat or falling n(w) without k means unreported absorption (fate class "k missing").
    Halves by sha1(path). Pattern variables: only n / n and k, formula type, thin film or bulk, material class (shelf), width of window, method words in the comment, year.

---
## Addendum 3 (2026-12-27 01:33Z, before any value is collected) - localised antiferromagnets, proposed by [name removed] at 00:31Z
Convention: H = (1/2) sum J_ij S_i S_j - g muB H S, antiferromagnetic J > 0, J(q) = sum_j J_0j exp(iqr); Theta < 0 for antiferromagnets.
  (i)  first moment of the susceptibility: k Theta = - S(S+1)/3 * J(0)      (exact, isotropic exchange)
  (ii) one-magnon instability of the saturated state: g muB Hsat = S [J(0) - J(Q)]   (exact if no bound state of magnons comes first)
M1a equality for known nets: r = -k Theta/(g muB Hsat) = (S+1)/6 on any net where all couplings join opposite sublattices; 2(S+1)/9 on the triangular net with one coupling. delta = ln(r_measured/r_forced).
M1b for every antiferromagnet, no net needed: adding (i) and (ii) gives the mean-field ordering temperature of the wave vector Q,
      T_mf = Theta + (S+1) g muB Hsat / (3k) = - S(S+1) J(Q) / (3k),
      and the real ordering temperature cannot lie above it: f = T_N / T_mf <= 1. The bound is proved for classical spins and for many quantum cases; I use it as exact for S >= 5/2.
      Three measurements (susceptibility, high-field magnetisation, ordering temperature) close one inequality; f > 1 is a failure.
Objects: S-state ions first (Eu2+, Gd3+ S=7/2; Mn2+, Fe3+ S=5/2), then Cu2+ and Yb3+ with S=1/2 (measured g). Values only from papers read in full text (arXiv) or already open; every value keeps its paper.
Corrections: single-ion anisotropy cancels to first order in the average over axes, so Theta and Hsat are averaged as (parallel + 2 perpendicular)/3 when both are given, otherwise the half difference typical of the class is the error;
  demagnetising field: Hsat carries an error of 0.3 mu0 Msat; Theta carries the larger of the stated error and 1 K, 10 % if the fit reaches below 3 T_N; Hsat above the measured field (extrapolated) is marked and not used for failures.
  Non-localised moments, valence change and first-order metamagnets are marked before the comparison.
Pull and bar as before. Halves by sha1(compound) parity. Pattern variables fixed now: metal or insulator, ion, dimension, sign of Theta, Hsat, lowest temperature of the fit.
