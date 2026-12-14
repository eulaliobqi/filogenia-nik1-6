#!/usr/bin/env python3
"""Remove sequencias identicas DENTRO da mesma especie (cabecalho 'especie|id'). Em empate, o primeiro
arquivo/entrada vence (queries sao dadas primeiro, entao o rotulo NIKn_CIKn prevalece sobre o ID do proteoma)."""
import sys
def read_fasta(path):
    name, buf = None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name: yield name, "".join(buf)
            name, buf = line[1:], []
        elif line: buf.append(line)
    if name: yield name, "".join(buf)
import csv, re
out, mapf, qtsv, files = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
loci = set()
for r in csv.DictReader(open(qtsv), delimiter="\t"):
    loci |= {x.upper() for x in r["gene_names"].split("|") if re.fullmatch(r"At\dg\d{5}", x, re.I)}
seen, names = {}, set()
with open(out, "w") as o, open(mapf, "w") as m:
    m.write("kept\tdropped_identical\n")
    for f in files:
        for h, s in read_fasta(f):
            sp = h.split("|")[0]
            if h in names: sys.exit(f"ERRO: cabecalho duplicado {h}")
            names.add(h)
            gid = h.split("|", 1)[1].upper()
            if sp == "Arabidopsis_thaliana" and re.sub(r"\.\d+$", "", gid) in loci:
                m.write(f"locus_da_query\t{h}\n"); continue   # copia do proteoma de um locus ja representado por uma query
            key = (sp, s)
            if key in seen: m.write(f"{seen[key]}\t{h}\n"); continue
            seen[key] = h; o.write(f">{h}\n{s}\n")
