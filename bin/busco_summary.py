#!/usr/bin/env python3
"""Le short_summary*.txt do BUSCO (um por especie) e escreve busco_summary.tsv + pass_species.txt."""
import argparse, glob, os, re, sys
ap = argparse.ArgumentParser(); ap.add_argument("--min-complete", type=float, required=True)
ap.add_argument("summaries", nargs="+"); a = ap.parse_args()
rows = []
for f in a.summaries:
    txt = open(f).read()
    m = re.search(r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%", txt)
    if not m: sys.exit(f"ERRO: nao consegui parsear {f}")
    # nome da especie = nome do arquivo sem prefixo/sufixo
    sp = re.search(r"short_summary\.specific\.[^.]+\.(.+)\.txt$", os.path.basename(f))
    if not sp: sys.exit(f"ERRO: nome inesperado {f}")
    c, s, d, fr, ms = map(float, m.groups())
    rows.append((sp.group(1), c, s, d, fr, ms))
with open("busco_summary.tsv", "w") as o:
    o.write("species\tcomplete\tsingle\tdup\tfragmented\tmissing\tpass\n")
    for r in rows: o.write("\t".join(map(str, r)) + f"\t{r[1] >= a.min_complete}\n")
with open("pass_species.txt", "w") as o:
    for r in rows:
        if r[1] >= a.min_complete: o.write(r[0] + "\n")
dropped = [r[0] for r in rows if r[1] < a.min_complete]
if dropped: print("ATENCAO: reprovadas no BUSCO:", dropped, file=sys.stderr)
