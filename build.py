#!/usr/bin/env python3
"""Inline data/evidence.json into template.html and write index.html.

The page ships as one file so it loads in a single request and also works
straight from the filesystem. Run after changing either input:

    python3 build.py
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
TPL = os.path.join(HERE, 'template.html')
DATA = os.path.join(HERE, 'data', 'evidence.json')
OUT = os.path.join(HERE, 'index.html')
MARK = '<!--DATA-->'

tpl = open(TPL, encoding='utf-8').read()
if MARK not in tpl:
    sys.exit(f'{TPL}: no {MARK} marker to replace')

raw = open(DATA, encoding='utf-8').read()
json.loads(raw)                                   # fail early on bad JSON
# </script> inside a JSON string would end the block early; nothing else needs escaping
safe = raw.replace('</', '<\\/')

html = tpl.replace(MARK, f'<script type="application/json" id="data">{safe}</script>')
open(OUT, 'w', encoding='utf-8').write(html)
print(f'index.html: {len(html) / 1024:.0f} KB ({len(raw) / 1024:.0f} KB of data)')
