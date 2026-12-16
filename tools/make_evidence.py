#!/usr/bin/env python3
"""Extract the real numbers for the lander into data/evidence.json.

Reads, never writes, two sibling repositories:
  ../ecm-atlas-data       annotation-reference/human_matrisome_v2.csv (the Homo sapiens matrisome list,
                          rev. 2014, from The Matrisome Portal,
                          https://sites.google.com/uic.edu/matrisome/), 00-metadata/,
                          04-data-merged/ecm_atlas_ecm_only.csv
  ../ecm-atlas-dashboard  data/consensus_reference.json, data/coverage.json

Rules carried over from the atlas's own documentation (ecm-atlas-data/CLAUDE.md):
  - cross-study statements use the sign of Log2FC and vote counts, never Zscore_Delta;
  - per-study rankings use Log2FC within that study only;
  - ECM claims are reported plasma-screened, with the unscreened view alongside;
  - studies are keyed on Study_ID; rows inside a study are collapsed by gene mean first.
"""
import json, os, glob
import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GH = os.path.dirname(HERE)
ATLAS = os.path.join(GH, 'ecm-atlas-data')
DASH = os.path.join(GH, 'ecm-atlas-dashboard')
OUT = os.path.join(HERE, 'data', 'evidence.json')

CATS = ['Collagens', 'ECM Glycoproteins', 'Proteoglycans',
        'ECM Regulators', 'ECM-affiliated Proteins', 'Secreted Factors']
r3 = lambda x: None if x is None or pd.isna(x) else round(float(x), 3)

# ------------------------------------------------------------ 1. the normal human matrisome
hm = pd.read_csv(os.path.join(ATLAS, 'annotation-reference', 'human_matrisome_v2.csv'))
hm['Notes'] = hm['Notes'].fillna('').str.strip()
normal = {
    'n_genes': int(len(hm)),
    'divisions': {d: int(n) for d, n in hm['Matrisome Division'].value_counts().items()},
    'categories': [{'cat': c, 'div': hm.loc[hm['Matrisome Category'] == c, 'Matrisome Division'].iloc[0],
                    'n': int((hm['Matrisome Category'] == c).sum())} for c in CATS],
    # curated sub-families the reference annotates in its Notes column
    'families': sorted([{'family': f, 'n': int(n),
                         'cat': hm.loc[hm['Notes'] == f, 'Matrisome Category'].mode().iloc[0]}
                        for f, n in hm.loc[hm['Notes'] != '', 'Notes'].value_counts().items()],
                       key=lambda r: -r['n']),
    'genes': {c: sorted(hm.loc[hm['Matrisome Category'] == c, 'Gene Symbol'].tolist()) for c in CATS},
    # Naba et al. 2016, Matrix Biol 49:10-24 — reported in the text, not recomputable here
    'naba2016': {
        'cite': 'Naba et al. 2016, Matrix Biology 49:10–24',
        'mouse_genes': 1110,
        'msigdb_sets': {'NABA_BASEMENT_MEMBRANES': 40},
        'detected_first_atlas': {'tissues': 14,
                                 'ECM Glycoproteins': '>60%', 'Collagens': '100%',
                                 'Proteoglycans': '~60%', 'ECM-affiliated Proteins': '~50%',
                                 'ECM Regulators': '>60%', 'Secreted Factors': '~25%'},
        'collagens_in_proteomicsdb': {'detected': 39, 'of': 44, 'tissues': 55},
    },
    # Shao et al. 2023, Nucleic Acids Res 51:D1519–D1530, Figure 2A and Results text:
    # share of the in-silico human matrisome with experimental evidence, MatrisomeDB 1.0 vs 2.0
    'matrisomedb2': {
        'cite': 'Shao et al. 2023, Nucleic Acids Research 51:D1519–D1530',
        'studies_v1': 17, 'studies_added': 25, 'new_tissues': 24,
        'coverage': {'ECM Glycoproteins': [82.6, 94.9], 'Collagens': [100.0, 100.0],
                     'Proteoglycans': [85.7, 100.0], 'ECM-affiliated Proteins': [59.1, 97.7],
                     'ECM Regulators': [72.7, 96.6], 'Secreted Factors': [46.5, 97.7]},
        'core': [89.4, 98.3], 'associated': [59.4, 97.3],
        'seq_coverage_avg': [24.6, 93.2],
        'aging_tissues_added': ['skin', 'lung', 'intervertebral disc'],
    },
}
sym2cat = dict(zip(hm['Gene Symbol'], hm['Matrisome Category']))

# ------------------------------------------------------------ 2. studies
e = pd.read_csv(os.path.join(ATLAS, '04-data-merged', 'ecm_atlas_ecm_only.csv'), low_memory=False)
# Ortholog_Key is uppercased; the human list is not always (C17orf58). Use the list's own spelling.
human_spelling = {s.upper(): s for s in hm['Gene Symbol']}
e['Ortholog_Key'] = e['Ortholog_Key'].map(lambda k: human_spelling.get(str(k).upper(), k))
e['Is_Plasma'] = e['Is_Plasma'].astype(str).str.lower().eq('true')
full_counts = {}
for f in glob.glob(os.path.join(ATLAS, '03-data-final', '*.csv')):
    sid = os.path.basename(f)[:-4]
    if '.variant-' in sid:
        continue
    full_counts[sid] = int(pd.read_csv(f, usecols=['Protein_ID'])['Protein_ID'].nunique())

studies = []
for sid in sorted(e['Study_ID'].unique()):
    md = json.load(open(os.path.join(ATLAS, '00-metadata', f'{sid}.json')))
    ag = {g['role']: g for g in md.get('age_groups') or [] if g['role'] in ('young', 'old')}
    def span(g):
        v = g['values']
        return {'lo': min(v), 'hi': max(v), 'unit': g['unit'], 'n': g.get('n_donors', g.get('n_samples'))}
    s = e[e['Study_ID'] == sid]
    studies.append({
        'id': sid, 'author': md['citation']['first_author'], 'year': md['citation']['year'],
        'journal': md['citation'].get('journal'), 'doi': md['citation'].get('doi'),
        'title': md['citation'].get('title'),
        'species': md['species'], 'organ': md['organ'], 'compartments': sorted(s['Compartment'].unique().tolist()),
        'method': md['quantification']['method'],
        'young': span(ag['young']), 'old': span(ag['old']),
        'proteins': full_counts.get(sid), 'ecm_genes': int(s['Ortholog_Key'].nunique()),
    })

# ------------------------------------------------------------ 3. coverage of the human matrisome
hset = set(hm['Gene Symbol'])
cov_study = []
for st in studies:
    keys = set(e.loc[e['Study_ID'] == st['id'], 'Ortholog_Key']) & hset
    by = {c: sum(sym2cat[k] == c for k in keys) for c in CATS}
    cov_study.append({'id': st['id'], 'n': len(keys), 'by_cat': by})
allkeys = set(e['Ortholog_Key']) & hset
nstud = e.groupby('Ortholog_Key')['Study_ID'].nunique()
coverage = {
    'union': len(allkeys), 'of': len(hset),
    'atlas_total': int(e['Ortholog_Key'].nunique()),  # the dashboard's count, incl. mouse genes off the human list
    'union_by_cat': {c: {'seen': sum(sym2cat[k] == c for k in allkeys),
                         'of': int((hm['Matrisome Category'] == c).sum())} for c in CATS},
    'by_study': cov_study,
    'genes_by_n_studies': {int(k): int(v) for k, v in nstud[nstud.index.isin(hset)].value_counts().sort_index().items()},
    'dashboard': json.load(open(os.path.join(DASH, 'data', 'coverage.json'))),
}

# ------------------------------------------------------------ 4. consensus (dashboard's reference)
cref = json.load(open(os.path.join(DASH, 'data', 'consensus_reference.json')))
plasma = e.groupby('Ortholog_Key')['Is_Plasma'].any()
def crow(r):
    return {'gene': r['gene'], 'cat': sym2cat.get(r['gene']), 'n': r['n_studies'], 'up': r['n_up'],
            'down': r['n_down'], 'dir': r['direction'], 'lfc': r3(r['mean_log2fc']),
            'p': r3(r['p']), 'plasma': bool(plasma.get(r['gene'], False))}
consensus = {
    'min_studies': cref['min_studies'],
    'n_tested_screened': cref['screened']['n_genes'], 'n_tested_all': cref['unscreened']['n_genes'],
    'screened': [crow(r) for r in cref['screened']['rows'][:20]],
    'unscreened': [crow(r) for r in cref['unscreened']['rows'][:20]],
}
top8 = cref['unscreened']['rows'][:8]
consensus['plasma_in_unscreened_top8'] = [r['gene'] for r in top8 if plasma.get(r['gene'], False)]

# per-study collapsed Log2FC (one value per gene per study), the basis of every view below
g = (e.groupby(['Study_ID', 'Ortholog_Key'])
       .agg(lfc=('Log2FC', 'mean'), plasma=('Is_Plasma', 'any'), cat=('Matrisome_Category', 'first'))
       .reset_index())
order = [s['id'] for s in studies]
heat_genes = [r['gene'] for r in consensus['screened'][:15]]
consensus['heatmap'] = {
    'genes': heat_genes, 'studies': order,
    'lfc': [[r3(g.loc[(g.Study_ID == s) & (g.Ortholog_Key == k), 'lfc'].squeeze())
             if ((g.Study_ID == s) & (g.Ortholog_Key == k)).any() else None for s in order]
            for k in heat_genes],
}

# ------------------------------------------------------------ 5. per organ: which way each category moves
organs = []
for st in studies:
    s = g[(g.Study_ID == st['id']) & g.lfc.notna()]
    sc = s[~s.plasma]
    cat_up = {}
    for c in CATS:
        x = sc[sc['cat'] == c]
        cat_up[c] = {'n': int(len(x)), 'up': int((x.lfc > 0).sum())}
    top_up = sc.nlargest(5, 'lfc')[['Ortholog_Key', 'lfc']].values.tolist()
    top_dn = sc.nsmallest(5, 'lfc')[['Ortholog_Key', 'lfc']].values.tolist()
    organs.append({
        'id': st['id'], 'organ': st['organ'], 'species': st['species'],
        'n': int(len(sc)), 'up': int((sc.lfc > 0).sum()), 'down': int((sc.lfc < 0).sum()),
        'n_all': int(len(s)), 'up_all': int((s.lfc > 0).sum()),
        'cat': cat_up,
        'top_up': [[k, r3(v)] for k, v in top_up], 'top_down': [[k, r3(v)] for k, v in top_dn],
    })

# atlas-wide category direction: one vote per (study, gene), plasma-screened
gs = g[~g.plasma & g.lfc.notna()]
cat_votes = {c: {'up': int((gs[gs['cat'] == c].lfc > 0).sum()),
                 'down': int((gs[gs['cat'] == c].lfc < 0).sum())} for c in CATS}

# every human matrisome gene: [symbol, category index, studies measuring it, up votes, down votes, plasma]
votes = g[g.lfc.notna()].groupby('Ortholog_Key').agg(up=('lfc', lambda s: int((s > 0).sum())),
                                                      dn=('lfc', lambda s: int((s < 0).sum())))
genes = []
for sym, cat in zip(hm['Gene Symbol'], hm['Matrisome Category']):
    n = int(nstud.get(sym, 0))
    v = votes.loc[sym] if sym in votes.index else None
    genes.append([sym, CATS.index(cat), n, int(v.up) if v is not None else 0,
                  int(v.dn) if v is not None else 0, int(bool(plasma.get(sym, False)))])

out = {
    'cats': CATS, 'genes': genes,
    'meta': {'atlas_rows_ecm': int(len(e)), 'studies': len(studies),
             'species': sorted(e['Species'].unique().tolist()),
             'organs': sorted(e['Organ'].unique().tolist())},
    'normal': normal, 'studies': studies, 'coverage': coverage,
    'consensus': consensus, 'organs': organs, 'cat_votes': cat_votes,
}
json.dump(out, open(OUT, 'w'), separators=(',', ':'))
print(f'{OUT}: {os.path.getsize(OUT) / 1024:.0f} KB')
