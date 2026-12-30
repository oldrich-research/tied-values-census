"""Second reading of the sources, 28 December 2026: makes the corrected intermediates that build.py and build_extra.py read beside those of the first run.

usage: python second_reading/run.py FOLDER ENSDF_PKL TML_DB TML_ARCHIVE NEW
       FOLDER       ATOMS, MATTER ... of the first run (first_run/PROVENANCE.tsv)
       ENSDF_PKL    written by first_run/ATOMS/code/ensdf.py
       TML_DB       written by first_run/MATTER/code/parse_tml.py
       TML_ARCHIVE  ThermoML.v2020-09-30.tgz of NIST
       NEW          folder for the results; it is the argument SECOND of build.py
The dated records in first_run/ stay as they are. What differs from them, and why, stands at the head of each program here and at the lines marked CORRECTED in build.py.
"""
import sys
from pathlib import Path
import ensdf_notes, m1_lifetimes, minerals, sound_differences
if len(sys.argv) != 6: raise SystemExit(__doc__)
U, pkl, db, tgz, N = (Path(x).resolve() for x in sys.argv[1:]); N.mkdir(parents=True, exist_ok=True)
ensdf_notes.run(U / 'ATOMS', pkl, N / 'ATOMS'); m1_lifetimes.run(U / 'ATOMS', N / 'ATOMS'); minerals.run(U / 'MATTER', N / 'MATTER'); sound_differences.run(U / 'MATTER', db, tgz, N / 'MATTER')
