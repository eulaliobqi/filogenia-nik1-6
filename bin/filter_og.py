#!/usr/bin/env python3
"""Filtra a lista de grupo externo (-o do IQ-TREE): remove membros cuja sequencia alinhada e identica a
de uma sequencia anterior do alinhamento (o IQ-TREE descarta duplicatas identicas e o -o falharia).
Uso: filter_og.py aln.fasta og.txt  -> imprime nomes separados por virgula."""
import sys
seqs, name = {}, None
order = []
for l in open(sys.argv[1]):
    l = l.rstrip("\n")
    if l.startswith(">"):
        name = l[1:].strip(); seqs[name] = []; order.append(name)
    elif name: seqs[name].append(l.strip())
seen, kept_seq = {}, {}
for n in order:
    s = "".join(seqs[n]).upper()
    seen.setdefault(s, n)          # o IQ-TREE mantem a 1a ocorrencia
    kept_seq[n] = (seen[s] == n)
og = [l.strip() for l in open(sys.argv[2]) if l.strip()]
miss = [n for n in og if n not in seqs]
# membros ausentes: normalmente removidos por serem so-gap (drop_empty.py); avisa, nao aborta
if miss: print(f"AVISO: {len(miss)} membro(s) do grupo externo ausente(s) do alinhamento (so-gap?): {miss[:5]}", file=sys.stderr)
keep = [n for n in og if n in seqs and kept_seq[n]]
if not keep: sys.exit("ERRO: nenhum membro do grupo externo sobrou apos remover duplicatas")
print(f"grupo externo: {len(keep)}/{len(og)} apos remover duplicatas identicas", file=sys.stderr)
print(",".join(keep))
