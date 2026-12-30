"""The relations: key -> (number in the paper, field, short name, law that forces it, kind, status, origin of the errors, unit of d, unit scale)

kind    L cross-check, two different quantities tied by physics;  T repeat, one quantity measured twice (another time, method or decay)
        (fixed when this program was written, before it ran, but after the shares of the first run were known)
status  plan for the relation: F in the initial plan;  A in a dated addition before the two sides were compared (HD 30339 had been seen before the one for relation 19);  P added later.
        The letters do not mean that the final cuts and calculations were fixed in advance
origin  p errors printed in the source tables;  c 95 per cent values assigned or passed on by the compilers of ThermoML, halved, plus fit errors;
        o partly or wholly our own estimate
unit    mixed: the rows come in two units (README, Exceptions), so only d/s is summarised, never d or s by itself
"""
R = {
 'A_branching':   (1,  'nuclei', 'gamma branching, two ways of feeding a level', 'one set of rates', 'T', 'F', 'p', 'ln'),
 'A_be2':         (2,  'nuclei', 'E2 strength against lifetime, first $2^+$ level', 'detailed balance', 'L', 'F', 'p', 'ln'),
 'A_alpha':       (3,  'nuclei', 'alpha against gamma level energies', 'conservation of energy', 'L', 'F', 'p', 'keV'),
 'A_xray':        (4,  'atoms', 'closed loops of X-ray lines', 'combination principle', 'L', 'F', 'p', 'eV'),
 'A_coupling':    (5,  'particles', 'width times branching over branching', 'factorisation', 'L', 'F', 'p', 'ln'),
 'A_masses':      (6,  'nuclei', 'mass and energy inputs against adjusted values', 'mass--energy balance', 'L', 'F', 'p', 'mixed'),
 'A_lifetime':    (7,  'nuclei', 'one level, one lifetime', 'exponential decay', 'T', 'P', 'p', 'ln'),
 'A_energy':      (8,  'nuclei', 'one transition, one energy', 'conservation of energy', 'T', 'P', 'p', 'keV'),
 'A_rankone':     (9,  'particles', 'production times decay, matrix of rank one', 'factorisation', 'L', 'P', 'p', 'ln'),
 'A_m1':          (10, 'atoms', 'M1 lifetime against wavelength', 'electrodynamics', 'L', 'P', 'p', 'ln'),
 'M_compress':    (11, 'liquids', 'compressibility: compression against sound', 'identity', 'L', 'F', 'c', 'ln'),
 'M_compress_mix':(12, 'liquids', 'the same, mixtures', 'identity', 'L', 'F', 'c', 'ln'),
 'M_evaporation': (13, 'liquids', 'heat of evaporation: calorimeter, pressure', 'Clausius--Clapeyron', 'L', 'F', 'c', 'ln'),
 'M_sublimation': (14, 'crystals', 'heat of sublimation: calorimeter, pressure', 'Clausius--Clapeyron', 'L', 'F', 'c', 'ln'),
 'M_triple_p':    (15, 'crystals', 'vapour pressures of crystal and liquid at melting', 'equilibrium', 'L', 'F', 'c', 'ln'),
 'M_triple_H':    (16, 'crystals', 'sublimation minus evaporation against fusion', 'cycle', 'L', 'F', 'c', 'kJ/mol'),
 'M_freezing':    (17, 'mixtures', 'freezing slope against heat of fusion', 'dilute solutions', 'L', 'F', 'c', 'ln'),
 'M_cp_pressure': (18, 'liquids', 'heat capacity under pressure against density', 'Maxwell relation', 'L', 'F', 'c', 'per 100 MPa'),
 'M_diffusivity': (19, 'liquids', 'conductivity against diffusivity and heat capacity', 'energy', 'L', 'F', 'c', 'ln'),
 'M_excess_cp':   (20, 'mixtures', 'excess heat capacity against heats of mixing', '$c_p^E=\\partial H^E/\\partial T$', 'L', 'F', 'c', 'J/(mol\\,K)'),
 'C_gibbs':       (21, 'mixtures', 'activity against heat of solution', 'Gibbs--Helmholtz', 'L', 'F', 'c', 'kJ/mol'),
 'C_solubility':  (22, 'mixtures', 'slope of solubility against heat of solution', 'Gibbs--Helmholtz', 'L', 'F', 'c', 'kJ/mol'),
 'C_azeotrope':   (23, 'mixtures', 'shift of an azeotrope against heats', 'Gibbs--Duhem', 'L', 'P', 'c', 'kJ/mol'),
 'C_kinetics':    (24, 'reactions', 'forward over reverse rate against equilibrium', 'detailed balance', 'L', 'A', 'o', 'ln'),
 'M_minerals':    (25, 'crystals', 'density: weighed against unit cell', 'conservation of mass', 'L', 'A', 'p', 'ln'),
 'M_magnets':     (26, 'crystals', 'Curie--Weiss temperature against saturation field', 'local moments', 'L', 'A', 'o', 'ln'),
 'S_orbits':      (27, 'stars', 'orbit in images against orbit in velocity', 'Kepler', 'L', 'F', 'p', 'ln'),
 'S_eclipse_clock':(28, 'stars', 'time of eclipse against velocity orbit', 'kinematics', 'L', 'F', 'p', 'periods'),
 'S_eclipse_spacing':(29, 'stars', 'spacing of two eclipses against velocity orbit', 'Kepler\'s equation', 'L', 'F', 'p', 'periods'),
 'S_central':     (30, 'stars', 'pull of a pair against the joining line', 'central force', 'L', 'F', 'p', 'rad'),
 'S_third_law':   (31, 'stars', 'directions of the two accelerations of a pair', 'action and reaction', 'L', 'F', 'p', 'rad'),
 'S_perspective': (32, 'stars', 'speed from perspective against Doppler speed', 'geometry', 'L', 'F', 'p', 'km/s'),
 'S_glaciers':    (33, 'Earth', 'glacier mass: stakes against surveys', 'conservation of mass', 'L', 'F', 'o', 'm/yr'),
 'S_pulsars':     (34, 'stars', 'motion of pulsars: timing against interferometry', 'geometry', 'T', 'F', 'p', 'mas/yr'),
 'S_gauges':      (35, 'Earth', 'two sea-level gauges against land motion', 'geometry', 'L', 'F', 'o', 'mm/yr'),
 'S_orbit_keeps': (36, 'stars', 'velocity amplitude of an orbit, then and now', 'mechanics', 'T', 'A', 'p', 'ln'),
 'S_asteroids':   (37, 'asteroids', 'asteroid mass: moon or probe against pull on others', 'gravitation', 'T', 'A', 'p', 'ln'),
}
# rows for which redistribution is restricted or permission is unclear (see README, NOT INCLUDED): whole relations, and relations of which a part of the rows is here
WITHHELD = ('A_be2', 'A_xray', 'M_minerals', 'S_pulsars', 'S_orbit_keeps', 'A_kratzer', 'C_kinetics')
PARTIAL = ('M_evaporation', 'M_sublimation', 'M_triple_H', 'M_freezing')
# numbers in the order of the two tables of the paper
_o = [k for o, q in (('p', 'L'), ('p', 'T'), ('c', 'LT'), ('o', 'LT')) for k in R if R[k][6] == o and R[k][4] in q]
R = {k: (_o.index(k) + 1, *R[k][1:]) for k in R}
# exceptions of the error scale, letters as in Table II of the paper
SCALE = {'A_alpha': 'c', 'A_masses': 'd', 'A_m1': 'e', 'M_minerals': 'f', 'S_orbits': 'g', 'S_pulsars': 'h', 'S_asteroids': 'i'}
