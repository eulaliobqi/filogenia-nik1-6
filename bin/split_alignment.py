#!/usr/bin/env python3
"""Fatia um alinhamento em ECD (ectodominio LRR, sem peptideo-sinal) e quinase, usando as coordenadas
UniProt de uma proteina de referencia presente no alinhamento."""
import argparse, csv, sys
def read_fasta(path):
    d, name, buf = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name: d[name] = "".join(buf)
            name, buf = line[1:], []
        elif line: buf.append(line)
    if name: d[name] = "".join(buf)
    return d
ap = argparse.ArgumentParser()
ap.add_argument("--aln", required=True); ap.add_argument("--ref", required=True)
ap.add_argument("--domains", required=True); a = ap.parse_args()
aln = read_fasta(a.aln)
label = a.ref.split("|", 1)[1]
row = next(r for r in csv.DictReader(open(a.domains), delimiter="\t") if r["label"] == label)
sp_end = int(row["sp_end"] or 0); tm_s = int(row["tm_start"]); k_s, k_e = int(row["kin_start"]), int(row["kin_end"])
ref = aln[a.ref]; res2col, n = {}, 0
for c, ch in enumerate(ref):
    if ch != "-": n += 1; res2col[n] = c
if n != int(row["length"]): sys.exit(f"ERRO: referencia tem {n} aa, UniProt diz {row['length']}")
def cut(c0, c1): return {k: v[c0:c1 + 1] for k, v in aln.items()}
regions = {"ecd": (res2col[sp_end + 1], res2col[tm_s - 1]), "kin": (res2col[k_s], res2col[k_e])}
for name, (c0, c1) in regions.items():
    with open(f"{name}.faa", "w") as o:
        for k, v in cut(c0, c1).items(): o.write(f">{k}\n{v}\n")
with open("regions.tsv", "w") as o:
    o.write("region\tcol_start\tcol_end\tn_cols\tref_residues\n")
    o.write(f"ecd\t{regions['ecd'][0]+1}\t{regions['ecd'][1]+1}\t{regions['ecd'][1]-regions['ecd'][0]+1}\t{sp_end+1}-{tm_s-1}\n")
    o.write(f"kin\t{regions['kin'][0]+1}\t{regions['kin'][1]+1}\t{regions['kin'][1]-regions['kin'][0]+1}\t{k_s}-{k_e}\n")
if regions["ecd"][1] >= regions["kin"][0]: sys.exit("ERRO: regioes ECD/quinase sobrepostas")
