#!/usr/bin/env python3
"""Remove sequencias que ficaram so com gaps/ambiguidades apos o ClipKIT (o IQ-TREE aborta nelas).
Uso: drop_empty.py in.faa out.faa ; lista os removidos em stderr (declarar nos Metodos/Material suplementar)."""
import sys
seqs, name, order = {}, None, []
for l in open(sys.argv[1]):
    l = l.rstrip("\n")
    if l.startswith(">"): name = l[1:].strip(); seqs[name] = []; order.append(name)
    elif name: seqs[name].append(l.strip())
drop = [n for n in order if set("".join(seqs[n]).upper()) <= set("-?X")]
with open(sys.argv[2], "w") as o:
    for n in order:
        if n not in drop: o.write(">" + n + "\n" + "".join(seqs[n]) + "\n")
print(f"drop_empty: {len(drop)} sequencia(s) so com gaps removida(s) de {len(order)}: {', '.join(drop)}", file=sys.stderr)
