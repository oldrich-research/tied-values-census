"""Relation 7: four of the typed lifetimes corrected at their papers; the calculated side is untouched. Runs r11_m1.py of the first run with the corrected list.

Fe XIV, Smith, Chutjian and Lozano, Phys. Rev. A 72, 062504 (2005): 17.0(2) ms. We had typed 2.0 for the error, after a later table that prints 1.7(2)E-2 s.
Fe X, 14.41(14) ms, Traebert and others, Astron. Astrophys. 415, L39 (2004): left out. It was not measured but extrapolated from Co, Ni and Cu, and the values of Co and Ni stand in our list.
Cl XIII, Traebert and others, Phys. Rev. A 66, 052507 (2002): ring 21.2(6) ms, Livermore trap 21.0(5) ms. We had the laboratories exchanged and 21.1.
Ar XIV, Lapierre and others, Phys. Rev. A 73, 052507 (2006): 9.573(4)(+12-5) ms; both parts in quadrature, mean of the two sides, 0.0095 ms. We had 0.0082.
Co XI: the group itself replaced 7.62(46) ms by 7.66(4) ms, Traebert, Reinhardt, Hoffmann and Wolf, J. Phys. B 39, 945 (2006); read in Aggarwal, Keenan and Msezane, Astron. Astrophys. 473, 995 (2007).
The laboratory of Ti XVIII (Heidelberg ring, not Livermore) and of Kr XVIII 22.7(10) ms (Livermore, not NIST) is put right as well, and every value gets its full reference.
"""
import subprocess, sys
REFS = {'Lapierre 2005/06': 'Lapierre and others, Phys. Rev. A 73, 052507 (2006)', 'Traebert 2000': 'Traebert and others, Astrophys. J. 541, 506 (2000)', 'Moehs & Church 1998': 'Moehs and Church, Phys. Rev. A 58, 1111 (1998)',
        'Serpa 1998': 'Serpa, Gillaspy and Traebert, J. Phys. B 31, 3345 (1998)', 'Traebert 2001': 'Traebert and others, Phys. Rev. A 64, 034501 (2001)', 'Brewer 2018': 'Brewer and others, Phys. Rev. A 98, 032501 (2018)',
        '1994': 'Yang, Church, Tu and Jin, Phys. Rev. A 50, 177 (1994)', '1998': 'Moehs and Church, Phys. Rev. A 58, 1111 (1998)', 'Brenner 2007': 'Brenner and others, Phys. Rev. A 75, 032504 (2007)',
        'Beiersdorfer 2003': 'Beiersdorfer, Traebert and Pinnington, Astrophys. J. 587, 836 (2003)', 'Moehs & Church 1999': 'Moehs and Church, Astrophys. J. 516, L111 (1999)',
        'Traebert 2004': 'Traebert, Saathoff and Wolf, J. Phys. B 37, 945 (2004)', 'Brenner 2009': 'Brenner and others, Astrophys. J. 703, 68 (2009)', 'Guise 2014': 'Guise and others, Phys. Rev. A 89, 040502 (2014)', '2001': 'Traebert and others, Phys. Rev. A 64, 042511 (2001)'}
SWAP = [("('Fe XIV','Al',26,5304.34,.06,17.0,2.0,'Kingdon','Smith',1.49e-2)", "('Fe XIV','Al',26,5304.34,.06,17.0,0.2,'Kingdon','Smith, Chutjian and Lozano, Phys. Rev. A 72, 062504 (2005)',1.49e-2)"),
        ("('Fe X','Cl',26,6376.27,.04,14.41,0.14,'Heidelberg ring','Traebert 2004',1.52e-2),\n", ""),
        ("('Cl XIII','B',17,None,None,21.2,0.6,'Livermore EBIT / ring','[24] in Froese Fischer 2016',0)", "('Cl XIII','B',17,None,None,21.2,0.6,'Heidelberg ring','Traebert and others, Phys. Rev. A 66, 052507 (2002)',0)"),
        ("('Cl XIII','B',17,None,None,21.1,0.5,'Heidelberg ring','[24] in Froese Fischer 2016',0)", "('Cl XIII','B',17,None,None,21.0,0.5,'Livermore EBIT','Traebert and others, Phys. Rev. A 66, 052507 (2002)',0)"),
        ("9.573,0.0082,'Heidelberg EBIT','Lapierre 2005/06'", "9.573,0.0095,'Heidelberg EBIT','Lapierre and others, Phys. Rev. A 73, 052507 (2006)'"),
        ("('Co XI','Cl',27,5169,5,7.62,0.46,'Heidelberg ring','Traebert 2004',3.6e-2)", "('Co XI','Cl',27,5169,5,7.66,0.04,'Heidelberg ring','Traebert and others, J. Phys. B 39, 945 (2006), as quoted in Astron. Astrophys. 473, 995 (2007)',3.6e-2)"),
        ("('Ti XVIII','B',22,None,None,0.627,0.010,'Livermore EBIT','[28] in Froese Fischer 2016',0)", "('Ti XVIII','B',22,None,None,0.627,0.010,'Heidelberg ring','Traebert and others, Phys. Lett. A 264, 311 (1999)',0)"),
        ("('Kr XVIII','K',36,6372,4,22.7,1.0,'NIST EBIT',", "('Kr XVIII','K',36,6372,4,22.7,1.0,'Livermore EBIT',")]
def run(first, new):
    code = new / 'code'; code.mkdir(parents=True, exist_ok=True); (new / 'data').mkdir(exist_ok=True); s = (first / 'code/r11_m1.py').read_text(encoding='utf-8')
    for a, b in SWAP: assert s.count(a) == 1, a; s = s.replace(a, b)
    for a, b in REFS.items(): s = s.replace(f"'{a}',", f"'{b}',")
    (code / 'r11_m1.py').write_text(s, encoding='utf-8'); (code / 'common.py').write_text((first / 'code/common.py').read_text(encoding='utf-8'), encoding='utf-8')
    subprocess.run([sys.executable, 'r11_m1.py'], cwd=code, check=True, capture_output=True)
    print('m1_lifetimes.tsv', len((new / 'data/m1_lifetimes.tsv').read_text(encoding='utf-8').split('\n')) - 2)
