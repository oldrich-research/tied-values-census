# METHOD — broken equalities, CHEMISTRY (frozen before any two sides were compared)

Source of all measurements: NIST ThermoML archive v2020-09-30 (11 923 papers, J. Chem. Eng. Data, J. Chem. Thermodyn.,
Fluid Phase Equilib., Thermochim. Acta, Int. J. Thermophys.; sha256 231161b5...8d7ec2). It holds what the authors measured, with DOI,
method and a 95 % uncertainty set by the NIST compilers; it holds no evaluated or gap-filled values. Second, later source: ILThermo
(NIST SRD 147, state 2026-07) for ionic liquids, used as the new-object test. Up to this point only counts, method names and labels of
each side on its own were read; no two sides were put together.

## Common rules
- object = one pure compound (R1, R4, R6), one ordered pair solute-in-solvent (R3, R7), one binary system (R2), one crystallising
  component in one binary system from one paper (R5).
- d = left side minus right side (R2, R3, R7 in kJ/mol or J/K/mol) or ln(left/right) (R1, R4, R5, R6). Exact law: d = 0.
- s = own error of d from the stated errors (95 % value / 2) and from the fit, plus the bound of the correction (below).
- several papers for one side: median of the papers; the spread between papers enters s (half the range / sqrt(n)).
- honest scatter of the class: S = 1.4826 * median |d - median(d)| over all objects of the relation (or of the named class).
- pull (stated) = d/s; pull (honest) = d / sqrt(s^2 + S^2).
- FAILURE = |pull honest| >= 4 AND |d| >= 3 S AND |d - median| >= 3 S. All failures are listed and chased; none is dropped silently.
- values which one paper derives from the other side are thrown out (method text, title, abstract); each failure is traced to the DOI.
- datasets flagged by the compilers (UFactor) stay in; the flag is a column.
- drugs, peptides, proteins, sugars of biology are left out where names show it.

## Relations, corrections, cuts
R1 acoustic closure, liquids at 0.1 MPa: kT = 1/(rho u^2) + T alpha^2 / (rho cp).  left = kT from rho(p) isotherms (Tait fit
   rho0/rho = 1 - C ln((B+p)/(B+p0)), at least 4 pressures, p_min <= 2 MPa, p_max >= 10 MPa); right = sound speed (ultrasonic, about 1-5 MHz) + calorimetric cp + alpha
   from rho(T). T = the common temperature closest to 298.15 K (and all common T in steps of 10 K for the temperature pattern).
   No approximation in the identity; possible physical breach only by sound dispersion/relaxation at MHz.
   Bound of extrapolation: C varied by +-0.006 when the span is below 30 MPa.
R2 heat capacity of mixing: CpE = (dHE/dT)_p at x = 0.5 (and 0.3, 0.7): left = measured Cp of the mixture minus mole-fraction mean of the pure Cp
   (or CpE as published), right = [HE(T2)-HE(T1)]/(T2-T1), T2-T1 >= 5 K, Redlich-Kister smoothing of each isotherm.
R3 Gibbs-Helmholtz at infinite dilution: left = R dln(gamma_inf)/d(1/T) from at least 3 temperatures (gas chromatography, dilutor, ...),
   right = calorimetric heat: (a) enthalpy of solution of the liquid solute at x_solute <= 0.02, (b) limit of HE/x x->0 with at least 1 point at x<=0.1.
   Temperature difference of the two sides: bound 0.03 kJ/mol per K.
R4 triple-point closure: ln p_liquid(Tfus) - ln p_crystal(Tfus) = 0, and [H_sub - H_vap](Tfus) - H_fus = 0. Each curve fitted ln p = a + b/T + c ln T,
   c fixed from dCp(sub) = -40 J/K/mol, dCp(vap) = -70 J/K/mol +- 40 (bound of the extrapolation, zero effect when data reach Tfus); extrapolation at most 60 K.
   Compounds with a listed solid-solid transition between the crystal data and Tfus are marked and corrected with its enthalpy.
R5 limiting slope of the liquidus: for x_i -> 1 the freezing line of a pure crystal has the slope R Tm^2/(nu H_fus): the slope counts particles.
   left = H_eff from the fit of ln x + A(1-x)^2 = -(H_eff/R)(1/T - 1/Tm) over 0.7 <= x < 1 (at least 4 points, Tm from the same paper, one free A),
   right = calorimetric H_fus. d = ln(H_eff/H_fus). Expected: 0 for one particle (nu = 1), -ln 2 ... for salts that dissociate; positive never
   unless solid solution (d > 0: flatter liquidus) or wrong H_fus. Bound: second fit with a cubic term, half the difference enters s.
R6 lambda = a rho cp: left = thermal conductivity, right = thermal diffusivity * density * heat capacity, liquids, 0.1 MPa, common T.
   (a and lambda from the same hot-wire run are not two sides; such pairs are marked and kept out of the verdict.)
R7 solubility: R dln x/d(-1/T) at x <= 0.01 against the calorimetric enthalpy of solution of the crystal at the same temperature. Activity slope neglected, bound
   0.05*H; hydrates and salts (nu = 2 factor) marked.

## Pattern
- variables fixed now: R1 viscosity, molar mass, temperature, class (ionic liquid / hydrogen-bonded / other), density method, sound method, year;
  R2 size of HE, self-associating or not, method; R3 class of solute, ln gamma_inf, temperature, solvent class; R4 method of either pressure, pressure at Tfus,
  Tfus, molar mass; R5 H_fus, entropy of fusion, Tm, method (visual / DTA-DSC), class of i, class of partner, year; R6 method, temperature; R7 ln x, Tm, class.
- halves: sha256 of the object key, first hex digit even = half A (open), odd = half B (sealed). Patterns are looked for in A only (Spearman, or
  difference of medians by class). What passes p < 0.05/(number of variables of that relation) in A is written to SEALED.md with sign and size and then tested once in B
  (one-sided p < 0.01), then on new objects (ILThermo, papers not in ThermoML) where they exist.
- predictions: at most three.
