#!/usr/bin/env python3
"""Generate PLACEHOLDER data for the matrix-bio lander.

Everything this writes is synthetic: protein names are real matrisome gene
symbols, but every count, year, study and paper record is made up so the
layout and the animations can be judged before the real ECM data arrives.

Output: data/ecm.json  (schema documented in README.md)
"""
import json, math, random, os
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'data', 'ecm.json')

rng = random.Random(20261212)
nprng = np.random.default_rng(20261212)

# ---------------------------------------------------------------- vocabularies
# research areas = the colour dimension (one per study)
AREA = ["Fibrosis & repair", "Cancer invasion", "Basement membrane", "Cartilage & bone",
        "Vascular & cardiac", "Neural ECM", "Skin & wound", "Immunity & inflammation"]
# matrisome division = secondary attribute of a protein
DIV = ["Collagens", "ECM glycoproteins", "Proteoglycans",
       "ECM regulators", "ECM-affiliated", "Secreted factors"]

# gene symbol -> (division, first-description year bias, fame 0..1)
GENES = {
0: """COL1A1 COL1A2 COL2A1 COL3A1 COL4A1 COL4A2 COL4A3 COL5A1 COL5A2 COL6A1 COL6A3 COL7A1
      COL8A1 COL9A1 COL10A1 COL11A1 COL12A1 COL13A1 COL14A1 COL15A1 COL17A1 COL18A1 COL19A1
      COL21A1 COL22A1 COL27A1 COL28A1""",
1: """FN1 LAMA1 LAMA2 LAMA3 LAMA4 LAMB1 LAMB2 LAMC1 LAMC2 NID1 NID2 FBN1 FBN2 ELN FBLN1 FBLN2
      FBLN5 EMILIN1 LTBP1 LTBP2 TNC TNR TNXB THBS1 THBS2 THBS4 SPARC SPP1 VTN AGRN MFAP2 MFAP4
      MFAP5 POSTN IGFBP3 IGFBP5 EDIL3 VWF ABI3BP COMP DPT ECM1 FNDC1 MATN2 MATN3 NPNT SMOC1
      SMOC2 SVEP1 TGFBI TINAGL1 VWA1""",
2: """ACAN VCAN BGN DCN LUM FMOD PRELP OGN OMD ASPN HSPG2 GPC1 GPC3 NCAN BCAN PODN CHAD EPYC
      KERA SPOCK1 SRGN IMPG1 PRG4 SDC1 SDC4""",
3: """MMP1 MMP2 MMP3 MMP7 MMP9 MMP12 MMP13 MMP14 TIMP1 TIMP2 TIMP3 TIMP4 ADAMTS1 ADAMTS4
      ADAMTS5 ADAMTS13 ADAM10 ADAM17 LOX LOXL1 LOXL2 PLOD1 PLOD2 P4HA1 P4HB CTSB CTSK CTSS
      SERPINE1 SERPINH1 PLAU PLAT PLG TGM2 BMP1 HTRA1 CAPN2 ELANE CELA1""",
4: """LGALS1 LGALS3 LGALS9 ANXA1 ANXA2 ANXA5 MUC1 MUC5AC C1QA C1QB SEMA3A SEMA4D PLXNA1 FREM1
      FRAS1 CSPG4 CLEC3B COLEC12 HAPLN1 CD44""",
5: """TGFB1 TGFB2 TGFB3 VEGFA PDGFB FGF2 FGF7 CCN2 CCN1 WNT5A SHH IGF1 HGF EGF S100A4 S100A8
      ANGPT1 ANGPT2 BMP2 BMP4 BMP7 GDF15 CXCL12 PF4 INHBA""",
}

# a handful of symbols everyone knows: they get the early years and the big counts
FAMOUS = {"COL1A1": 1.00, "FN1": .97, "MMP9": .95, "TGFB1": .96, "COL4A1": .86, "VEGFA": .93,
          "MMP2": .92, "LAMB1": .80, "ELN": .82, "ACAN": .80, "CD44": .88, "TIMP1": .80,
          "SPP1": .84, "LGALS3": .83, "COL3A1": .85, "DCN": .78, "VCAN": .76, "TNC": .79,
          "HSPG2": .74, "POSTN": .78, "LOX": .76, "CCN2": .77, "SERPINE1": .79, "MMP14": .80,
          "SPARC": .75, "COL2A1": .76, "BGN": .72, "MMP13": .74, "ADAMTS5": .70, "COL1A2": .80}

# a nudge for well-known symbols, so the map's neighbourhoods read true
AREA_HINT = {"COL1A1": 0, "COL1A2": 0, "COL3A1": 0, "TGFB1": 0, "CCN2": 0, "SERPINE1": 0,
             "LOX": 0, "POSTN": 0, "MMP9": 1, "MMP2": 1, "MMP14": 1, "TIMP1": 1, "LGALS3": 1,
             "SPP1": 1, "LAMB1": 2, "LAMA1": 2, "LAMC1": 2, "NID1": 2, "HSPG2": 2, "COL4A1": 2,
             "COL4A2": 2, "AGRN": 2, "ACAN": 3, "COL2A1": 3, "COMP": 3, "PRG4": 3, "ADAMTS5": 3,
             "ELN": 4, "FBN1": 4, "VEGFA": 4, "LOXL1": 4, "EMILIN1": 4, "NCAN": 5, "BCAN": 5,
             "HAPLN1": 5, "TNR": 5, "SEMA3A": 5, "COL17A1": 6, "COL7A1": 6, "FN1": 6, "DCN": 6,
             "CD44": 7, "LGALS1": 7, "ANXA1": 7, "C1QA": 7, "S100A8": 7, "MMP12": 7}

# latent "programmes": proteins that share these are cited in the same studies
PROG = ["fibrosis", "invasion", "basementmembrane", "cartilage", "vessel", "neural", "skin", "immune"]
# which research areas each division leans on (rows sum ~1 after noise)
DIV_AREA = {
 0: [.26, .16, .10, .16, .10, .03, .13, .06],
 1: [.17, .17, .24, .07, .12, .07, .11, .05],
 2: [.13, .14, .08, .30, .09, .09, .07, .10],
 3: [.22, .27, .05, .09, .10, .04, .11, .12],
 4: [.10, .21, .07, .06, .09, .13, .08, .26],
 5: [.24, .20, .05, .07, .17, .06, .11, .10],
}
DIV_YEAR = {0: 1968, 1: 1980, 2: 1982, 3: 1990, 4: 1992, 5: 1988}

prots = []
for div, blob in GENES.items():
    for sym in blob.split():
        prots.append({'sym': sym, 'div': div})
N = len(prots)

# ---------------------------------------------------------------- fame, counts
for p in prots:
    f = FAMOUS.get(p['sym'], 0.0)
    if not f:
        f = min(.68, max(.05, nprng.beta(1.7, 4.2)))
    p['fame'] = float(f)
prots.sort(key=lambda p: -p['fame'])

TOT_DOCS = 2140
# first-description years for symbols with a well-known history
YEAR_HINT = {"ELN": 1957, "MMP1": 1962, "COL1A1": 1963, "COL1A2": 1965, "COL3A1": 1969,
             "COL2A1": 1969, "FN1": 1970, "ACAN": 1972, "LAMB1": 1979, "HSPG2": 1980,
             "TGFB1": 1983, "DCN": 1986, "MMP9": 1989, "VEGFA": 1989, "CD44": 1989,
             "MMP2": 1990, "TNC": 1986, "POSTN": 1993, "CCN2": 1991, "ADAMTS5": 1999}
for k, p in enumerate(prots):
    # heavy-tailed: top protein in ~1/3 of all studies, long tail at 12
    n = 700 * (p['fame'] ** 3.1) + 11
    n *= 1 + nprng.normal(0, .12)
    p['n'] = int(max(12, min(TOT_DOCS * .40, round(n))))
    y = DIV_YEAR[p['div']] + (1 - p['fame']) * 26 - 8 * p['fame'] + nprng.normal(0, 4.5)
    p['y'] = YEAR_HINT.get(p['sym'], int(max(1954, min(2019, round(y)))))
    p['drug'] = bool(nprng.random() < .09 + .33 * p['fame'])

prots.sort(key=lambda p: (-p['n'], p['sym']))
for i, p in enumerate(prots):
    p['r'] = i + 1

# ---------------------------------------------------------------- latent space
# each protein gets a programme mix; neighbours and the map come from it
L = np.zeros((N, len(PROG) + len(DIV)))
for i, p in enumerate(prots):
    base = np.array(DIV_AREA[p['div']], dtype=float)
    if p['sym'] in AREA_HINT:
        base = base * .5
        base[AREA_HINT[p['sym']]] += .55
    mix = nprng.dirichlet(base * 13 + .10)
    L[i, :len(PROG)] = mix
    L[i, len(PROG) + p['div']] = .34          # division pulls its members together
L = L / np.linalg.norm(L, axis=1, keepdims=True)

S = L @ L.T
np.fill_diagonal(S, -1)
for i, p in enumerate(prots):
    p['nb'] = [int(j) for j in np.argsort(-S[i])[:8]]

# 2-D layout: PCA of the latent space, then a few rounds of light repulsion
Lc = L - L.mean(0)
U, s, Vt = np.linalg.svd(Lc, full_matrices=False)
XY = U[:, :2] * s[:2]
XY += nprng.normal(0, .012, XY.shape)
for _ in range(220):                           # spread crowded dots apart
    d = XY[:, None, :] - XY[None, :, :]
    dist = np.sqrt((d ** 2).sum(-1)) + 1e-6
    push = np.clip(.055 - dist, 0, None)[..., None] * d / dist[..., None]
    np.fill_diagonal(push[..., 0], 0); np.fill_diagonal(push[..., 1], 0)
    XY += push.sum(1) * .55
XY -= XY.min(0); XY /= XY.max(0)
XY = XY * .94 + .03
for i, p in enumerate(prots):
    p['xy'] = [round(float(XY[i, 0]), 4), round(float(XY[i, 1]), 4)]

# ---------------------------------------------------------------- the studies
STUDY_WORD = {
 0: ["Fibrotic remodelling", "Scar maturation", "Myofibroblast programme", "Stiffness and repair"],
 1: ["Invasive front", "Matrix tracks in metastasis", "Desmoplastic stroma", "Tumour margin"],
 2: ["Basement membrane assembly", "Laminin network", "Barrier integrity", "Epithelial anchorage"],
 3: ["Cartilage turnover", "Bone matrix mineralisation", "Joint degeneration", "Growth plate"],
 4: ["Vessel wall mechanics", "Cardiac matrix", "Elastic lamellae", "Perfusion and matrix"],
 5: ["Perineuronal nets", "Neural matrix plasticity", "Glial scar", "Axon guidance matrix"],
 6: ["Wound closure", "Dermal architecture", "Re-epithelialisation", "Skin ageing matrix"],
 7: ["Matrix and innate immunity", "Damage-associated matrix", "Leukocyte traffic", "Matrikines"],
}
MODEL = ["in human tissue", "in the mouse", "in organoids", "in a cohort study",
         "across single-cell atlases", "in engineered gels", "in zebrafish", "in explants"]

docs = []
for k in range(TOT_DOCS):
    a = k % len(AREA) if k < len(AREA) else rng.randrange(len(AREA))
    title = f"{rng.choice(STUDY_WORD[a])} {rng.choice(MODEL)}"
    docs.append([f"s{k:04d}", f"{title} ({k + 1:04d})", a])

# assign studies to proteins so that each protein's area split follows its programme mix
by_area = {a: [k for k, d in enumerate(docs) if d[2] == a] for a in range(len(AREA))}
for i, p in enumerate(prots):
    mix = L[i, :len(PROG)] / L[i, :len(PROG)].sum()
    picks = set()
    draw = nprng.choice(len(AREA), size=p['n'] * 2, p=mix)
    for a in draw:
        if len(picks) >= p['n']:
            break
        pool = by_area[int(a)]
        picks.add(pool[rng.randrange(len(pool))])
    while len(picks) < p['n']:
        picks.add(rng.randrange(TOT_DOCS))
    p['e'] = sorted(picks)
    area = [0] * len(AREA)
    for k in p['e']:
        area[docs[k][2]] += 1
    p['area'] = area
    p['mf'] = area.index(max(area))

# previous release, for the "vs 2024" column
for p in prots:
    if nprng.random() < .055:
        p['o'] = None
    else:
        p['o'] = int(max(5, round(p['n'] / (1.055 + nprng.normal(0, .07)))))
old_rank = sorted([p for p in prots if p['o']], key=lambda p: -p['o'])
for i, p in enumerate(old_rank):
    p['or'] = i + 1

# ---------------------------------------------------------------- landmark papers
PAPER_T = [
 "A complete inventory of the {d}", "Mechanical control of {w}", "Single-cell map of {w}",
 "Proteomic atlas of the {d}", "{d} turnover in disease", "Matrix stiffness drives {w}",
 "Structure of the {d} network", "Degradomics of the {d}", "A reference matrisome of {w}",
 "Fibre architecture in {w}", "Crosslinking and {w}", "Spatial profiling of {w}"]
PAPER_W = ["fibrosis", "tumour invasion", "basement membrane assembly", "cartilage ageing",
           "vascular stiffening", "perineuronal nets", "wound repair", "matrix immunity"]
SUR = ["Abe", "Baran", "Chen", "Dufour", "Erdem", "Faber", "Gupta", "Haas", "Ibarra", "Jansen",
       "Kaur", "Lindqvist", "Moreau", "Nakata", "Okafor", "Petrov", "Quinn", "Rossi", "Sato",
       "Tanaka", "Ueda", "Vargas", "Weiss", "Yilmaz", "Zhou"]
papers = []
for k in range(132):
    t = rng.choice(PAPER_T).format(d=DIV[rng.randrange(6)].lower(), w=rng.choice(PAPER_W))
    t = t[0].upper() + t[1:]
    y = int(max(1972, min(2024, round(2002 + nprng.normal(0, 13)))))
    n = int(max(14, round(260 * (nprng.beta(1.5, 6.5)) + 14)))
    pi = rng.randrange(min(70, N))
    papers.append({'t': t, 'a': f"{rng.choice(SUR)} et al.", 'y': y, 'n': n, 'pi': pi,
                   'e': sorted(rng.sample(range(TOT_DOCS), min(n, 40)))})
papers.sort(key=lambda w: -w['n'])
for i, w in enumerate(papers):
    w['r'] = i + 1
    w['o'] = None if nprng.random() < .12 else int(max(6, round(w['n'] / (1.07 + nprng.normal(0, .08)))))
old_w = sorted([w for w in papers if w['o']], key=lambda w: -w['o'])
for i, w in enumerate(old_w):
    w['or'] = i + 1

# ---------------------------------------------------------------- the race
Y0, Y1 = 1955, 2026
RACERS = prots[:40]
# momentum year = when half of a protein's literature exists; hand-set for the leaders so
# the replay actually changes hands, formulaic for the rest
MOM = {"ELN": 1969, "COL3A1": 1976, "FN1": 1984, "COL1A2": 1988, "MMP9": 1998, "TGFB1": 1997,
       "MMP2": 2000, "COL1A1": 2002, "VEGFA": 2008, "CD44": 2004, "SPP1": 2003, "MMP14": 2009,
       "TIMP1": 1999, "LGALS3": 2007, "COL4A1": 1994, "ACAN": 1993, "POSTN": 2013, "LOX": 2012}
race = []
for p in RACERS:
    mid = MOM.get(p['sym'], float(np.clip(p['y'] + 22 + nprng.normal(0, 6), 1978, 2016)))
    k = .19 + .09 * nprng.random()
    raw = [1 / (1 + math.exp(-k * (y - mid))) for y in range(Y0, Y1 + 1)]
    last = raw[-1]
    c = [int(round(p['n'] * v / last)) for v in raw]
    c = [v if y + Y0 >= p['y'] else 0 for y, v in enumerate(c)]
    race.append({'i': prots.index(p), 'c': c})

keys = {}
for w in sorted(papers, key=lambda w: w['y']):
    if w['y'] not in keys and w['n'] >= 40:
        keys[w['y']] = {'t': w['t'], 'a': w['a'], 'n': w['n']}

# ---------------------------------------------------------------- map regions
regions = []
for a in range(len(AREA)):
    members = [i for i, p in enumerate(prots) if p['mf'] == a]
    if len(members) < 4:
        continue
    pts = XY[members]
    wt = np.array([prots[i]['n'] for i in members], dtype=float)
    cx, cy = (pts * wt[:, None]).sum(0) / wt.sum()
    regions.append({'t': AREA[a], 'x': round(float(cx), 4), 'y': round(float(cy), 4), 'n': len(members)})

# ---------------------------------------------------------------- write
out = {
 'meta': {'date': '2026-12-01', 'docs': TOT_DOCS, 'refs': 418203, 'placeholder': True,
          'source': 'SYNTHETIC PLACEHOLDER DATA'},
 'AREA': AREA, 'DIV': DIV,
 'E': docs,
 'P': [{'id': p['sym'].lower(), 'a': p['sym'], 'div': p['div'], 'y': p['y'], 'n': p['n'],
        'r': p['r'], 'o': p['o'], 'or': p.get('or'), 'drug': p['drug'],
        'area': p['area'], 'xy': p['xy'], 'nb': p['nb'], 'e': p['e'],
        'wd': f"{DIV[p['div']]} · first described {p['y']}"} for p in prots],
 'W': papers,
 'RACE': {'y0': Y0, 'y1': Y1, 'R': race, 'K': keys},
 'REG': regions,
}
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with open(OUT, 'w') as f:
    json.dump(out, f, separators=(',', ':'))
print(f"{OUT}: {N} proteins, {TOT_DOCS} studies, {len(papers)} papers, "
      f"{os.path.getsize(OUT) / 1024:.0f} KB")
