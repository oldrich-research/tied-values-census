# METHOD R9 (second pass, frozen before any forward/reverse pair was put together) — detailed balance of gas reactions
Relation: k_f(T)/k_r(T) = K(T) (microscopic reversibility; both directions thermal). Only A+B = C+D (no pressure dependence, Kp = Kc).
Rates: NIST Chemical Kinetics Database (SRD 17, web version 2026), section "Experiment", second order, direct A-n-Ea entries; reviews and theory not used.
K(T): enthalpies at 298.15 K from ATcT version 1.220, entropies and heat capacities from the Burcat/Goos/Ruscic polynomials. Known weakness: a few radical enthalpies in ATcT are tied
  also to kinetic equilibria (HBr, HI + alkyl radicals); marked where a failure or a perfect agreement could come from that.
For each pair: T* = the temperature inside the overlap of the ranges at which the smaller number of papers on the two sides is largest (ties: closest to the log middle); ln k = median over papers
  valid at T*; error per side = max(0.15, spread MAD of papers)/sqrt(n). d = ln k_f - ln k_r - ln K. s adds the enthalpy error /RT and 0.05 for entropies.
Bar for a failure: |d| >= 4 honest errors and >= 3 S, as in METHOD.md. Also the slope in T (value of d at the low and high end of the overlap) is listed.
Every failure: read the detail page (was one side computed from the other?), then papers one by one.
