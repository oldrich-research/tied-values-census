"""Second reading of ENSDF, step before build.py: values that the source itself marks as adopted, and what else is no measurement of the quantity compared.

The first run looked for the word 'adopted' only in notes on the one field concerned and only on their first line. An evaluator often writes one note for
several fields ("J,T$From Adopted Levels") or continues a note on the next line. This program reads every note whole, decides which values it marks, and
repeats the mark directly at the value, in the form that the programs of the first run recognise. Then it runs those programs again, with changes to the matching of levels and
the handling of flags (LIMIT, SEARCH, ALL_FLAGS below). The rules state what is intended; they do not catch every note (residual_sample.tsv).

Rules (relations 2, 15, 16, 17 and the patterns that use the same rows)
  flags     a level or gamma ray belongs to a flagged note if any of its flags does: the character in column 77 and every one listed as FLAG=... on its
            continuation lines (one flag in three stands only there; the first run read column 77 alone).
  adopted   a half-life, gamma energy or gamma intensity is left out if a note says that the value itself is the adopted one, whatever other fields the
            note names and in whichever sentence it says so. Notes are read clause by clause: which value does the clause describe, and for which energies or
            band? Notes without a field count if they name the quantity, or say that all data are adopted. A general note with exceptions ("unless otherwise
            noted") gives way only to a note of its own or a flag that names another origin of the very number in the field. A note about the placement of a
            gamma ray, one that only uses an adopted branching, or quotes the adopted value beside the measured one, marks nothing. Computed from an adopted
            strength counts as adopted.
  width     a field for the half-life that the evaluator relabels ("T$LABEL=g|G{-0}{+2}/|G") or explains as a partial width, or a product or ratio of
            widths, is not the total width and is left out.
  circular  an alpha line is left out if a note says that the energy of the level it feeds was derived from alpha energies or from Q(alpha), alone or together
            with gamma rays, or from the alpha decay when no gamma ray leaves the level. The note nearest to the level decides (its own, that of its flag, the
            general one); one that gives only an error or a second value decides nothing. If the decay set names no alpha origin, the matched level of the adopted
            set is asked too: its own note counts always, a flagged or general one if no gamma ray leaves the level in the decay set.
  window    a level is matched to the adopted one within max(1.5 keV, 3 errors), now at most 5 keV (gamma energies: max(1 keV, 3 errors), at most 5 keV),
            and not at all if a second adopted level lies within the error of its own energy. The first run paired 65Fe 397(12) keV, 1.12 s, with the
            level at 397.6 keV, 420 ns, although the isomer at 393.6 keV was meant, and 210Rn 1709(30) keV with the level at 1664.7 keV.
"""
import collections, csv, pickle, re, subprocess, sys
from pathlib import Path

# ---- notes as blocks: a line with continuation sign ' ' or '1' opens a block, the others continue it
ONE = r"%?[A-Z][A-Z0-9/]*(?:\([^)$]{0,40}\))?"
HEAD = re.compile(r"^\s*([^$]{0,90}?)\$\s*(.*)$", re.S); LIST = re.compile(rf"{ONE}(?:[\s,+\-]+{ONE})*[+\-]?")
OLD = re.compile(r"^\s*(\S{1,40}?)\s{2,}(\S.*)$|^\s*(%?[A-Z][A-Z0-9/]*\([^)$]{1,40}\)(?:,%?[A-Z][A-Z0-9/]*\([^)$]{1,40}\))*)\s+(\S.*)$", re.S)   # older form: list of fields, blanks, text; or fields with flags and one blank
def flags(o):
    """all flags of a level, gamma or alpha record: column 77 and the lists FLAG=... of its continuation lines"""
    return set(o['flag'].strip()) | {c for t in o.get('cont', ()) for x in re.findall(r'(?:^|\$)\s*FLAG\s*=\s*([^$]*)', t) for c in x if c.isalnum()}
def split(s): return {a: set(b.replace(',', '').replace(' ', '')) for a, b in re.findall(r"(%?[A-Z][A-Z0-9/]*)(?:\(([^)$]*)\))?", s or '')}
def blocks(com):
    """[(record type, {field: flags}, text)]"""
    L = []
    for rt, c, t in com:
        if c in ' 1' or not L or L[-1][0] != rt: L.append([rt, t.rstrip()])
        else: L[-1][1] += ' ' + t.strip()
    out = []
    for rt, t in L:
        m = HEAD.match(t) or OLD.match(t); h, x = [y for y in m.groups() if y is not None] if m else ('', '')
        if m and h.strip() and not LIST.fullmatch(h.strip()): m = None
        out.append((rt, split(h), x) if m else (rt, {}, t.strip()))
    return out

# ---- does a note say that the value itself is the adopted one?
def plain(t): return re.sub(r'\{[-+]([^{}]*)\}', r'\1', t)   # E{-|a} -> E|a, {+30}Mg -> 30Mg
def clauses(t): return [x.strip() for x in re.split(r'(?<=[.;])\s+(?=\S)', plain(t).strip()) if x.strip()]
AD = re.compile(r'\badop(?:t|et|)ed\b', re.I)   # with the two misspellings the archive holds
ELSE = re.compile(r"adop\w+\s+(?:(?:value|values)\s+(?:of|for)\s+)?(?:\d*\|?g|gamma|\|G|\|a|\|d|J\b|spin|branch|BR\b|I\|g|B\(|g\.s|mixing|properties|decay|transition|mult|E\b|%|R\b|T-?1/2)", re.I)
CALC = re.compile(r"B\(|deduc|comput|calcul|\busing\b|assum|\|G-?\|?g?|branching|differ|inconsist|disagree|compar|agree|matrix|width|\bcf\b|\bothers?\b|in contrast|however|authors|\bnot\b|excluded|discrep", re.I)
SRC = re.compile(r"(?:\bfrom[a-z]?\b|\btaken\b|\bas\b|\bquoted\b)[^.;]{0,45}?\badop\w+|^\W*(?:the )?adop\w+|\(adopted\)|^\W*(?:values? |given |listed |nominal |as )*in (?:the )?(?:\w+ )?['\"]?adop\w+|^\W*(?:[<>]?[\d.]+ (?:\|?[a-z]{1,3}|keV|\|ms)?\s*(?:\d+ |\{I[^}]*\} )?)in (?:the )?['\"]?adop\w+|^\W*see (?:the )?(?:\w+ )?adop\w+ (?:levels?|gammas?|values?|data ?set)\W*(?:$|(?:for|regarding) half-li)", re.I)
THING = re.compile(r"\(adopted\)|\badop(?:t|et|)ed\b(?:['\"]|\s*[.;,)]|\s*$|\s+(?:levels?|values?|gammas?|data|sets?|half|T-?1/2|energ|E\|?g|I\|?g|B\(|\d*\|?g\b|\|g|branch|intens|relative|photon|results?))", re.I)   # adopted what? not 'adopted by', 'adopted where'
ABOUT = re.compile(r"plac(?:ed|ement)|assign|multipolar|existence|order(?:ed|ing)|level scheme|deexcit|expect|comment|footnote|conflict|relocated|absent|corresponding|feeds|doublet|cascade|measured value|^\W*\|D", re.I)   # the note is about where the line belongs, not about its energy
TAKEN = re.compile(r"(?:\b(?:taken|data|values?|energ(?:y|ies)|are|is)|\|g(?:'?s| rays?)?) from (?:the )?['\"]?adop\w+ (?:levels?|gammas?|data ?set|values?)", re.I)
STRENGTH = re.compile(r'\W*(?:calculated|computed|deduced|obtained|from)\W[^.;]{0,30}?adopted B\(', re.I)
EXC = re.compile(r'except|unless|otherwise|if not|where not|not (?:given|noted|indicated)|others', re.I)
FROM_PAPER = re.compile(r"\b(?:from|by|in) (?:the )?(?:19|20)\d\d[A-Z][A-Za-z]\w\w", re.I)
def named(x, at): return any(abs(float(v) - e) < 1.01 for v in re.findall(r'(?<![\w.])\d+\.?\d*(?![\w.]*[A-Z])', re.sub(r'\b(?:19|20)\d\d[A-Z]\w+', ' ', x)) for e in at)
RANGE = re.compile(r"(?:E\|g|energ\w*|\|g'?s?)[^.;<>|]{0,25}(<|>|\|<|\|>)\s*([\d.]+)", re.I)
def in_range(x, at):
    """a clause that names the energies it holds for: None if it names none"""
    i = AD.search(x).start(); m = min(RANGE.finditer(x), key=lambda m: abs(m.start() - i), default=None)
    if not m or not at: return None
    v = float(m.group(2).rstrip('.')); return at[-1] < v if '<' in m.group(1) else at[-1] > v
def is_adopted(t, own_word=None, value=None, at=(), width=False, name=None, sd=False):
    """own_word: what the field holds; "adopted <own_word>" then names the value itself (gammas, intensities). value: the number in the field.
    at: energies of the level and of the gamma ray, for notes that name them. width: the field holds a level width, not a time.
    name: for notes that are not headed by the field; only a clause that names the quantity itself then counts. sd: the level belongs to a superdeformed band"""
    C = clauses(t)
    return any(attributes(x, k, C, own_word, value, at, width, name, sd) for k, x in enumerate(C) if AD.search(x))
LATER = re.compile(r"\b(?:from|as (?:given |listed )?in)\b[^.;]{0,45}?\badop\w+", re.I)
SET = re.compile(r"\badop\w+['\"]?\W{0,2}(?:levels?|gammas?|values?|data|sets?|half|T-?1/2|energ|E\|?g|I\|?g|\|g|branching|intens)|\badop\w+ E\(level", re.I)   # the adopted what? not 'adopted by', 'adopted here'
NO_SOURCE = re.compile(r"differ|agree|compar|consist|expect|uncertaint|\berrors?\b|\bsome\b|\bothers?\b|\bparent|\bif\b|deduc|calcul|comput|\busing\b|assum|normali|omitted|absent|not (?:given|included|adopted|considered)|\bsame\b|correspond|\bsee\b|\bcf\b|of (?:the )?E\d|\bproposed\b|\bratio|\bB\(|duplicat|deviat|discrepan|\bseem|misprint|reaction|based on|under comments|\bthose\b|/I|one would|adopted in", re.I)
NOT_HERE = re.compile(r"\bseem|under comments|duplicat|normali[sz]ed|adopted in (?:the )?adop|\bomit|(?:are|is|were) (?:given|listed) in (?:the )?adop|questionable", re.I)   # the clause speaks of another table, another value or a doubt
def attributes(x, k, C, own_word, value, at, width, name, sd):
    """does clause k of the note, which holds the word adopted, say that the value in the field is the adopted one?"""
    i = AD.search(x).start(); head, tail = x[:i], x[i:]
    m = re.search(r'\blevels? (?:below|up to) (?:the )?([\d.]+)', x)
    if m and at and at[0] >= float(m.group(1).rstrip('.')): return False      # "For levels below 7000, energies are rounded values from Adopted Gammas"
    if own_word:                                                              # gamma rays: notes that name the source of some lines or of one quantity only
        if re.search(r'normal[- ](?:deformed )?band members are from (?:the )?adop', x, re.I): return not sd   # superdeformed bands have another source there
        r = in_range(x, at)                                                   # "from 1980Be.. (for E|g>400), from the Adopted Gammas (E|g<400)"
        if r is False: return False
        if r and LATER.search(x) and SET.search(x): return True
        if re.search(r'^\W*\|g expected from (?:the )?adop|taken by [^.;]{0,12} from (?:the )?adop', x, re.I): return True
        near = re.split(r'\bfrom\b[^,;]*(?:,|\band\b)', head)[-1]            # "E|g from 1980Be.., I|g from adopted gammas": only the last part belongs to the word
        mine, other = (N_E, N_I) if own_word is GAMMA else (N_I, N_E)
        if other.search(near) and not mine.search(near) and not re.search(r'\bdata\b|\bvalues?\b', near, re.I): return False
        named_here = mine.search(near)
    else: near, named_here = head, N_T.search(head)
    if name or k:                                                             # not headed by the field, or a later sentence: it must itself say where the value was taken from
        if not LATER.search(x) or not SET.search(x) or NO_SOURCE.search(near) or NOT_HERE.search(x) or (not own_word and re.search(r'branching', x)) or (own_word is not None and ABOUT.search(near) and not named_here) or re.search(r'adop\w+ (?:levels?|values?|gammas?)\W+(?:is|was|gives?|indicates?|have|has|the)\b|expect|should be|one (?:gets|deduces|obtains|would)', tail, re.I): return False
        q = re.search(r'=\s*([\d.]+)', near)
        if q and value is not None and float(q.group(1).rstrip('.')) != value: return False   # a second value beside the one in the field
        if name: return bool(named_here)
        if named_here: return bool(own_word) or not re.search(r'\|G', x)
        if re.search(r"multipol|mult\b|\|d\b|convers|branching|\bJ\b|spin|parit|Q\(|place|assign|level scheme|order|scheme", near, re.I) or not own_word and re.search(r'\benerg|E\(', near, re.I): return False
        return bool(re.search(r'(?:energ\w*|intensit\w*|data|values?|\|g(?:s)?|\bis|\bare|here)\W+(?:\w+ ){0,3}?(?:from|as)\b', x, re.I) or re.match(r'\W*from\b', x, re.I))
    if not THING.search(x) or ABOUT.search(head) or re.search(r'adopted in (?:the )?adopted|(?:are|is) from this (?:data|study|work)|same (?:value|as)|(?:above|below) (?:the )?adopted', x, re.I) or re.search(r'(?:19|20)\d\d[A-Z][A-Za-z]\w\w, adopted', x): return False
    if width and re.search(r'half-li', head, re.I): return False           # "Half-life from Adopted Levels and |G from 1976Sc..."
    if re.search(r'\benerg', head, re.I) and not own_word and not re.search(r'T-?1/2|half-li|\bT\b', head, re.I): return False   # about the level energy only
    m = re.search(r'below (?:the )?([\d.]+)[- ]?(?:keV)?', head)
    if m and at and at[0] >= float(m.group(1)): return False                  # "rays from levels below the 7000 keV level are from Adopted Gammas, ..."
    e = EXC.search(re.sub(r'^\W*(?:unless|except (?:as|when|where)) (?:otherwise )?(?:noted|stated|indicated)(?: otherwise)?', '', head, flags=re.I))   # "Unless noted otherwise from Adopted Gammas" excepts nothing by itself
    if e: e = EXC.search(head); return bool(at) and named(head[e.start():], at)                    # "measured ..., except for the 2956-keV level, which is from Adopted Levels"
    e = EXC.search(tail)
    if e and at and named(tail[e.start():], at): return False                # "from Adopted Levels, except the 544 level from ce(t)"
    if FROM_PAPER.search(head) and not re.search(r'\bnot\b', head, re.I): return False   # "values with uncertainties are from 2002Ku.., the others from Adopted Gammas"
    if STRENGTH.match(x) and not re.search(r'measured|from B\(', x, re.I): return True
    if re.search(r'B\(|deduc|comput|calcul|\|G|branching|conversion', head, re.I) and not own_word: return False
    if TAKEN.search(x): return True                                           # "not observed in this data set; data are taken from Adopted Gammas"
    if ELSE.search(x) and not re.search(r'adop\w+ (?:levels|values?|data)', x, re.I) and not (own_word and own_word.search(x)): return False
    if not SRC.search(x): return False
    if re.search(r'adop\w+ (?:levels|values?)\s*:\s*\W*\d|^\W*the adopted [^.;]{1,25} is\b|^\W*adopted intensities are', x, re.I): return False    # quotes another value than the one in the field
    m = re.match(r'\W*([\d.]+)\b[^.;]{0,20}\bin (?:the )?\W?adop', x)
    if m and value is not None and float(m.group(1)) != value: return False
    if re.search(r'\bonly\b', head, re.I) or re.search(r'\w\W+see\b', head, re.I): return False   # "from this reaction only, see Adopted Levels for all"
    return not CALC.search(head) and len(head) < 60
OTHER = re.compile(r"^\W*(?:others?\b|also\b|see\b|cf\b|(?:the )?values? (?:from|of|in) (?:this|the present)|data (?:from|of) this|this dataset|from this dataset)", re.I)
REF = re.compile(r'\b(?:19|20)\d\d[A-Z][A-Za-z]\w\w\b')
ORIGIN = re.compile(r"\b(?:from|using|measured|deduced|average|DSAM?|RDDM|RDM|recoil|delayed coin|pulsed|centroid|weighted)\b|\(t\)|^\W*(?:[\d.]+\W[^.;]{0,14})?(?:19|20)\d\d[A-Z][A-Za-z]\w\w\b", re.I)   # says where a number comes from, or is the bare citation
REMARK = re.compile(r"\bnot (?:been )?(?:observed|reported|seen|listed|given|measured|resolved|confirmed)\b|^\W*(?:seen|observed|weak|placed|placement|transition|delayed \|g)\b", re.I)
def overrides(t, value):
    """does a note at the value itself give another origin of the number that stands in the field? A note that quotes only other numbers describes other values"""
    for x in clauses(t):
        if OTHER.search(x) or REMARK.search(x) or not ORIGIN.search(x): continue
        q = re.sub(r'\b\d+\|g|\|g\(\d+\)', ' ', REF.sub(' ', x)); n = re.findall(r'(?<![\w.])(\d+\.?\d*|\.\d+)(?=\s*(?:\|m?s|[munpfk]?s\b|keV|ps\b|d\b|h\b|m\b|y\b|\d+\b|\{I|\s+from|\s*\())', q)
        if not n or any(float(v) == value for v in n): return True
    return False
def number(s):
    m = re.match(r'\s*([\d.]+(?:E[+-]?\d+)?)', s or ''); return float(m.group(1)) if m and m.group(1) != '.' else None
ALL = re.compile(r"^\W*all (?:\|g-ray |other |the )?(?:data|information|properties)\b(?P<but>[^.;]{0,60}?)\s*(?:are|is|were)?\s*(?:taken )?from (?:the )?['\"]?adop\w+", re.I)
def all_adopted(r, t, rt, name):
    """"All data are from Adopted Levels, Gammas, except ...": a note of the whole set (r blank) or of all levels or gamma rays"""
    for x in clauses(t):
        m = ALL.search(x)
        if m and r in (' ', rt) and not (re.search(r'except|other than', m.group('but'), re.I) and name.search(m.group('but'))) and not re.search(r'E ?\|?<|comments', m.group('but')): return True
    return False
def marked(own_com, fl, gen, rt, field, extra=None, own_word=None, value=None, at=(), width=False, name=None, sd=False):
    """'' or the note that marks the value in FIELD of a level (rt L) or gamma (rt G)"""
    ask = lambda t, f: is_adopted(t, own_word, value, at, width, None if field in f or (extra and not f and extra.search(t)) else name, sd)
    own = [(t, f) for r, f, t in own_com if r == rt]; flagged = [(t, f) for r, f, t in gen if r == rt and any(fl & v for v in f.values())]
    mine = [t for t, f in own if field in f or (extra and not f and extra.search(t))] + [t for t, f in flagged if fl & f.get(field, set())]   # notes on this very field
    for t, f in own:
        if (field in f or name or extra and not f and extra.search(t)) and ask(t, f): return 'own: ' + t
    for t, f in flagged:
        if (fl & f[field] if field in f else name) and ask(t, f): return 'flag: ' + t
    for r, f, t in gen:
        whole = not f and all_adopted(r, t, rt, name)
        if not whole and (r != rt or any(f.values()) and not (field in f and not f[field]) or not (field in f or name or extra and not f and extra.search(t)) or not ask(t, f)): continue
        first = next(x for x in clauses(t) if AD.search(x))
        if not EXC.search(first) and not (whole and EXC.search(t)): return 'general: ' + t   # no exception named: it holds for every value, whatever a further note adds
        if not any(overrides(o, value) for o in mine): return 'general: ' + t   # an exception is taken only where a note gives another origin of this number
    return ''
N_T = re.compile(r"T-?1/2|T\(1/2\)|half-li\w*", re.I); N_E = re.compile(r"\bE\(?\|g\)?(?:'s)?|\|g(?:-| )?(?:rays?)?(?:-| )energ\w*|\bgamma(?:-ray)? energ\w*", re.I); N_I = re.compile(r"\bI\(?\|g\)?(?!\+)|\|g(?:-| )?(?:rays?)?(?:-| )(?:intensit\w*|branching\w*)|\bbranchings?\b(?! ratio)", re.I)
HALF = re.compile(r'T-?1/2|T\{-1/2\}|half-li', re.I); GAMMA = re.compile(r'adop\w+ (?:levels?,? ?(?:and )?)?(?:\|?g|gammas?|E\|?g|gamma-ray)\b(?! (?:branch|propert))', re.I); BRANCH = re.compile(r'adop\w+ (?:levels?,? ?(?:and )?)?(?:\|?g|gammas?|branch|I\|g|intens|relative|photon)', re.I)

# ---- does the half-life field hold a partial width?
LAB = re.compile(r'\bLABEL\s*=\s*(.*)', re.I); TOTAL = re.compile(r'^(?:T(?:\{-1/2\})?(?:1/2)?|\|G(?:\{-tot\})?|WIDTH|HALF-?LIFE)(?:\s*(?:or|,)\s*(?:\|G|WIDTH))?(?:\s*\((?:k|m)?eV\))?\s*$', re.I)
def partial_width(d):
    lab = [LAB.search(t).group(1).strip() for rt, _, t in d['com'] if rt == 'L' and re.match(r'\s*T\b', t) and LAB.search(t)]
    return next((x for x in lab if not TOTAL.match(x)), None) or next((t for r, f, t in blocks(d['com']) if r == 'L' and 'T' in f and re.match(r'\W*values? corresponds? to g\|G', t, re.I)), None)

# ---- was the level energy derived from the alpha lines?
A_EN = re.compile(r"\bE ?\(?\|a|\bQ ?\(?\|a|\|DQ|\|D ?\(?E\)?\(?\|a|(?:\|a|alpha)[- ](?:decay |particle |group )*energ|energ(?:y|ies|etics) (?:differences?|intervals?|of)\b[^.;]{0,50}(?:\|a|alpha)\b|(?:\|a|alpha)[- ](?:decay )?(?:spectrum|peaks|groups)\b", re.I)
A_DEC = re.compile(r"\b(?:from|using|based on)\b[^.;]{0,70}(?:\|a[- ]?(?:particle )?(?:decays?|data)\b|\|a [\d.#]+ decay)", re.I)
G_EN = re.compile(r"E ?\(?\|g|\|g[- ]?(?:ray)?s? ?energ|\|g-ray|\bfrom [\d.]+\|g|\|g\|g|\|a-?\|g[- ]coin", re.I)
DER = re.compile(r"\b(?:from|deduc\w+|calculat\w+|comput\w+|deriv\w+|based on|using|estimat\w+|obtain\w+|average|suggested)\b", re.I)
def origin(t, l, field=True):
    """where a note says that the energy of the level comes from: 'alpha', 'other', or None if it does not say. Second values ("Other: ...", "E|a gives ...") do not count"""
    for x in clauses(t):
        if OTHER.search(x) or re.search(r'\bif\b|\bgives?\b|\byields?\b|listed in comments', x, re.I): continue
        q = re.match(r'\W*E(?:\(level\))?\s*=\s*([\d.]+)', x)
        if q and float(q.group(1).rstrip('.')) != l['E']: continue   # a second value, unless it is the one in the field
        if not field and not re.search(r'level energ|E\(level\)|energy of (?:the|this) level', x, re.I): continue
        g, a, d = G_EN.search(x), A_EN.search(x), DER.search(x); d = d and a and d.start() < a.end() or a and a.start() < 3   # 'derived from ...' stands before what it is derived from
        if re.search(r'\bfrom\b[^.;]{0,40}\badop\w+\b(?! ?Q)', x, re.I): return 'other'
        m = re.search(r'(?:above|for \|DE>|>)\s*([\d.]+) keV', x)
        if a and m: big = (l['dE'] or 0) if '|DE' in x else l['E']; return 'alpha' if big > float(m.group(1)) else 'other'    # "gamma rays for |DE<4 keV and E|a for |DE>4 keV", "above 445 keV from E|a"
        m = re.search(r'except (?:for )?the E\(level\)=([\d.]+)', x)
        if g and m: return 'alpha' if abs(float(m.group(1)) - l['E']) < .5 else 'other'
        if g and a and re.search(r'(?:unless|except)[^;]*$', x[g.end():], re.I) and a.start() > g.end(): return 'other'   # "fit to E|g, unless noted as from E|a"
        if g and not a: return 'other' if not re.search(r'above', t) or not A_EN.search(plain(t)) else next((k for k in (origin(y, l) for y in clauses(t)[1:]) if k == 'alpha'), 'other')
        if a and d: return 'alpha'          # also where gamma rays entered beside alpha energies: such a level is not independent of the line
        if A_DEC.search(x) and not l['g']: return 'alpha'   # "from the alpha decay", and no gamma ray leaves the level
    return None
def circular(d, l, adopted=None):
    if not l['E']: return ''
    w = said(d, l)
    if w or not adopted: return w
    m = [x for x in adopted['levels'] if x['E'] is not None and abs(x['E'] - l['E']) <= max(1, l['dE'] or 0)]   # the decay set may be silent, and the adopted set of the same nucleus tell it
    w = said(adopted, min(m, key=lambda x: abs(x['E'] - l['E']))) if m else ''
    return 'adopted set, ' + w if w and (not l['g'] or w.startswith('own')) else ''
def said(d, l):
    B = blocks(d['com']); fl = flags(l)
    for name, N in (('own', [(t, 'E' in f) for r, f, t in blocks(l['com']) if r == 'L' and ('E' in f or not f)]), ('flag', [(t, True) for r, f, t in B if r == 'L' and fl & f.get('E', set())]), ('general', [(t, True) for r, f, t in B if r == 'L' and 'E' in f and not f['E']])):
        k = [(origin(t, l, q), t) for t, q in N]
        for w, t in k:
            if w == 'alpha': return f'{name}: {t}'
        if any(w == 'other' for w, _ in k): return ''   # the note nearest to the value decides; one that gives only an error or a remark leaves the word to the next
    return ''

def annotate(ds, log):
    """writes the mark of the source at the value, in the words the first-run programs look for"""
    n = collections.Counter(); best = {}
    for d in ds:
        if 'ADOPTED' in d['id'].upper() and len(d['levels']) > len(best.get(d['nuc'], {'levels': ()})['levels']): best[d['nuc']] = d
    def tell(what, d, l, value, note): n[what] += 1; log.append((what, d['nuc'], d['id'], l['Es'], value, note[:300].replace('\t', ' ')))
    for d in ds:
        if 'ADOPTED' in d['id'].upper(): continue
        gen = blocks(d['com']); sdb = {c for r, f, t in gen if r == 'L' and re.search(r'\bSD\b|super-?deformed', t) for c in f.get('BAND', ())}; pw = partial_width(d); al = bool(re.search(r'\bA DECAY', d['id'].upper()))
        for l in d['levels']:
            if l['T']:
                m = marked(blocks(l['com']), flags(l), gen, 'L', 'T', HALF, value=number(l['T']), at=(l['E'] or 0,), width=bool(re.search(r'EV\s*$', l['T'])), name=N_T)
                if m: l['com'].insert(0, ('L', ' ', 'T$from Adopted Levels')); tell('half-life adopted', d, l, l['T'] + ' ' + l['dT'], m)
                if pw and re.search(r'EV\s*$', l['T']): l['com'].insert(0, ('L', ' ', 'T$taken from a partial width')); tell('half-life field holds a partial width', d, l, l['T'] + ' ' + l['dT'], pw)
            if al and l['a']:
                m = circular(d, l, best.get(d['nuc']))
                if m:
                    for a in l['a']: a['com'].insert(0, ('A', ' ', 'E$level energy deduced from alpha energies')); tell('level energy from alpha energies', d, l, a['Es'], m)
            for g in l['g']:
                own = blocks(g['com']); g['flags'] = sorted(flags(g)); sd = bool(sdb & flags(l))
                m = marked(own, flags(g), gen, 'G', 'E', own_word=GAMMA, value=g['E'], at=(l['E'] or 0, g['E'] or 0), name=N_E, sd=sd)
                if m: g['com'].insert(0, ('G', ' ', 'E$from adopted gammas')); tell('gamma energy adopted', d, l, g['Es'], m)
                m = marked(own, flags(g), gen, 'G', 'RI', own_word=BRANCH, value=g['RI'], at=(l['E'] or 0, g['E'] or 0), name=N_I, sd=sd)
                if m: g['com'].insert(0, ('G', ' ', 'RI$from adopted gammas')); tell('gamma intensity adopted', d, l, g['Es'] + ' ' + g['RIs'], m)
    return n

LIMIT = {'r8_build.py': 'tol=max(1.5,3*(l[\'dE\'] or 0))', 'r8_build2.py': 'tol=max(1.5,3*(l[\'dE\'] or 0))', 'r1_build.py': 'tol=max(1.5,3*(l[\'dE\'] or 0))', 'r9_run.py': 'tol=max(1.0,3*(l[\'dE\'] or 0))'}
SECOND = 'near[1][0]<max(1.0,2*near[0][0])'
ONE_FLAG = "(ft.get(g['flag'],'') if g['flag']!=' ' else '')"; ALL_FLAGS = "' '.join(ft.get(x,'') for x in g.get('flags',g['flag'].strip()))"   # notes on intensities that belong to any flag of the line
SEARCH = {'r1_build.py': 'max(15,3*tol)', 'r9_run.py': "abs(e-l['E'])<15"}   # how far the first run looked for a second level; a level known worse than that needs a wider look
def run(first, pkl, new):
    """first: ATOMS folder of the first run, pkl: ensdf.pkl made by its program ensdf.py, new: folder for the corrected intermediates"""
    code, work = new / 'code', new / 'work'; code.mkdir(parents=True, exist_ok=True); work.mkdir(exist_ok=True)
    for f in ('ensdf.py', 'common.py', 'r1_build.py', 'r8_build.py', 'r8_build2.py', 'r9_run.py', 'alpha_build.py'):
        s = (first / 'code' / f).read_text(encoding='utf-8')
        if f in LIMIT: assert s.count(LIMIT[f]) == 1, f; s = s.replace(LIMIT[f], LIMIT[f].replace('tol=', 'tol=min(5,') + ')'); assert s.count(SECOND) == 1, f; s = s.replace(SECOND, SECOND[:-1] + ",l['dE'] or 0)")
        if f in SEARCH: assert s.count(SEARCH[f]) == 1, f; s = s.replace(SEARCH[f], "max(15,3*tol,l['dE'] or 0)" if f == 'r1_build.py' else "abs(e-l['E'])<max(15,l['dE'] or 0)")
        if f == 'r1_build.py': assert s.count(ONE_FLAG) == 1, f; s = s.replace(ONE_FLAG, ALL_FLAGS)
        (code / f).write_text(s, encoding='utf-8')
    ds = pickle.load(open(pkl, 'rb')); log = []; print('marked', dict(annotate(ds, log))); pickle.dump(ds, open(work / 'ensdf.pkl', 'wb'))
    with open(work / 'marked.tsv', 'w', encoding='utf-8') as h: h.write('why\tnuclide\tdata_set\tlevel\tvalue\tnote\n'); [h.write('\t'.join(r) + '\n') for r in log]
    for f in ('r1_build.py', 'r8_build.py', 'r8_build2.py', 'r9_run.py', 'alpha_build.py'): print(f, subprocess.run([sys.executable, f], cwd=code, check=True, capture_output=True, text=True).stdout.split('\n')[0][:200], flush=True)
