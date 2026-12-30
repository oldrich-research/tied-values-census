# Addition 3 (second pass), written before the two sides were compared
R11 mass of an asteroid: side 1 = orbit of its moon or a spacecraft (methods Bin-*, SPACE, flyby); side 2 = pull on other bodies (DEFLECT = close encounters, EPHEM = planetary ephemerides). Source: SsODNet datacloud, every measurement kept (not the recommended value).
Side 1 per object: weighted median of the Bin/space values (scatter as error if larger). Side 2: every single measurement counts as one pull; per object also the weighted median of all, and of the last 10 years.
d = ln(M_pull / M_moon); pull as in METHOD. Pattern variables fixed now: mass, year of the measurement, method (DEFLECT/EPHEM), signal to noise.
Expected trap: a pull of the planets is a sum of many bodies; small bodies absorb the errors of their neighbours, and only positive masses are printed, so small ones should come out too heavy.
Sun Dec 27 01:38:31 UTC 2026
