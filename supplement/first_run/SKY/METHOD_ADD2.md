# Addition 2 to METHOD, written before the look
R10 isotropy of periastron. omega = argument of periastron of the visible star in a velocity orbit. Space has no preferred direction, and a radial-velocity search treats +v and -v, and time forward and backward, alike. omega -> omega+180 flips the sign of v, omega -> -omega (with sign) reverses time. So <sin omega> = 0 and <cos omega> = 0 whatever the detection efficiency (only cos 2 omega may be non-zero). Barr (1908) noticed an excess of omega in 0..180 in ground orbits.
Data: Gaia DR4 nss_two_body_orbit solution_type SB1, subtype Elliptical, e/sigma_e > 5, e > 0.03; expected scatter 1/sqrt(2N). Half: mod(source_id/128,2) = 0 LOOK, = 1 SEALED.
Groups: period (1,2,3,5,10,20,50,100,300,1000,...), colour (hot < 0.5, 0.5-1, 1-1.5, > 1.5), later e and K. Failure: |<sin>| or |<cos>| > 4 sigma and repeated in the SEALED half.
Control: Orbital (astrometry, omega defined modulo 180: sin and cos average out by convention, not usable); AstroSpectroSB1 (omega from both).
Meaning of a failure: something knows the direction of time or the sign of velocity: gas streams, tides (light and velocity distortion), line blends, a fault of the program.
Sun Dec 27 01:20:44 UTC 2026
