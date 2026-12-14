#!/usr/bin/env python3
"""Aborta se os nomes das folhas da arvore diferirem dos nomes das sequencias do alinhamento
(algumas ferramentas trocam caracteres especiais silenciosamente)."""
import re, sys
aln = {l[1:].strip() for l in open(sys.argv[1]) if l.startswith(">")}
txt = open(sys.argv[2]).read()
leaves = set(re.findall(r"[(,]([^(),:;]+)(?=[:,)])", txt))
miss, extra = aln - leaves, leaves - aln
if miss or extra:
    sys.exit(f"ERRO nomes: ausentes na arvore={sorted(miss)[:5]} extras={sorted(extra)[:5]}")
print(f"nomes ok: {len(aln)} folhas", file=sys.stderr)
