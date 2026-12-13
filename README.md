# matrix-bio-lander

The landing page for the ECM Aging Atlas: how the extracellular matrix changes with age
across organs. It is a single HTML file plus one JSON file of data. There is no framework
and no build step at view time, and it works from `file://` as well as from GitHub Pages.
It links out to the full dashboard (`ecm-atlas-dashboard`).

## Files

| file | what it is |
| --- | --- |
| `index.html` | the built page, which is what GitHub Pages serves |
| `template.html` | the source: markup, CSS and JavaScript, with a `<!--DATA-->` marker |
| `data/evidence.json` | every number on the page, inlined into `index.html` at build time |
| `tools/make_evidence.py` | extracts `data/evidence.json` from the sibling repositories (read-only) |
| `build.py` | `template.html` + `data/evidence.json` → `index.html` |
| `archive/` | the original placeholder mockup (template, generator, synthetic data), kept for reference |

```bash
../ecm-atlas-data/env/bin/python tools/make_evidence.py   # after an atlas rebuild
python3 build.py                                          # after editing template.html
```

## Where the numbers come from

- **Normal human matrisome**: `ecm-atlas-data/annotation-reference/human_matrisome_v2.csv`,
  which is the *Homo sapiens* matrisome list (rev. 2014, 1,027 genes) from The Matrisome Portal
  (https://sites.google.com/uic.edu/matrisome/), defined in Naba et al. 2012, *Molecular & Cellular Proteomics*
  11(4):M111.014647. Figures on the first matrix atlas and the mouse matrisome are quoted from
  Naba et al. 2016, *Matrix Biology* 49:10–24.
- **Experimental detection of the matrisome**: MatrisomeDB 1.0 vs 2.0 per-category coverage,
  read from Figure 2A of Shao et al. 2023, *Nucleic Acids Research* 51:D1519–D1530, and
  hard-coded in `tools/make_evidence.py` (`normal.matrisomedb2`).
- **Studies, coverage and per-organ results**: `ecm-atlas-data/04-data-merged/ecm_atlas_ecm_only.csv`
  and `00-metadata/*.json`.
- **Consensus top 10 and the blood-protein view**: `ecm-atlas-dashboard/data/consensus_reference.json`
  (the dashboard's own sign-test table) and `coverage.json`.

The rules from the atlas's own documentation are followed: cross-study statements use the
direction of change and the number of agreeing studies only, never z-score magnitudes;
per-study rankings use fold change within that study; and the ECM view sets blood proteins
aside while still showing the unscreened view one click away.

## What is on the page

1. **Hero**: all 1,027 human matrisome genes as dots piled by category. Lit dots are measured
   in the aging studies, and gold dots are the top-10 consensus proteins.
2. **The normal human matrix**: category sizes, the largest named families, and how much has been detected (MatrisomeDB 1.0 vs 2.0).
3. **The open question**: a highlighted band asking how the matrix changes with age, the
   context from the project write-up ("atlas v3"), and what the atlas does (gather,
   harmonise, compare), with a link to the dashboard.
4. **The studies**: young vs old age spans per organ, with human and mouse shown separately.
5. **Coverage**: share of each category measured by each study, genes by number of studies,
   and the aging studies compared with MatrisomeDB 2.0.
6. **Consensus**: top 10 vote strips, a toggle that brings blood proteins back in, and a
   heatmap of the top 15 genes across all 11 studies.
7. **Organ by organ**: category direction across all studies, then one card per study.
8. **Dashboard link** and sources.

## To do before publishing

- Set `DASHBOARD_URL` near the top of the script in `template.html`, then rebuild. Until
  then the dashboard buttons scroll to the dashboard band.
- The atlas and dashboard data are not yet public. This page shows results derived from
  them, so publishing the page releases those results.
