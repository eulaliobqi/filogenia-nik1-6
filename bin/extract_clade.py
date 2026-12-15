#!/usr/bin/env python3
"""Etapa CLADE: a partir da arvore ampla (FastTree), enraiza num grupo externo distante, localiza o clado
LRR-RLK II (MRCA dos 11 queries NIK/CIK + SERK), valida monofilia e emite membros + relatorio de curadoria.
NADA e descartado automaticamente: ramos longos so sao sinalizados."""
import argparse, csv, statistics, sys
import dendropy
from support_reroot import reroot_keep_support   # reenraiza sem deslocar os suportes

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
ap.add_argument("--tree", required=True); ap.add_argument("--fasta", required=True)
ap.add_argument("--queries-tsv", required=True); ap.add_argument("--root-on", default="BRI1")
ap.add_argument("--long-factor", type=float, default=3.0); ap.add_argument("--out", default="clade")
a = ap.parse_args()

roles = {}
for r in csv.DictReader(open(a.queries_tsv), delimiter="\t"):
    roles["Arabidopsis_thaliana|" + r["label"]] = r["role"]
ing = [k for k, v in roles.items() if v == "ingroup"]
serk = [k for k, v in roles.items() if v == "outgroup_serk"]
far = [k for k, v in roles.items() if v == "outgroup_far"]
seqs = read_fasta(a.fasta)
missing = [k for k in roles if k not in seqs]
if missing: sys.exit(f"ERRO: queries ausentes do FASTA: {missing}")

tree = dendropy.Tree.get(path=a.tree, schema="newick", preserve_underscores=True, rooting="force-unrooted")
leaf = {n.taxon.label: n for n in tree.leaf_node_iter()}
miss_t = [k for k in roles if k not in leaf]
if miss_t: sys.exit(f"ERRO: queries ausentes da arvore: {miss_t}")
root_leaf = "Arabidopsis_thaliana|" + a.root_on
reroot_keep_support(tree, leaf[root_leaf].edge)
tree.encode_bipartitions()

def mrca(labels): return tree.mrca(taxon_labels=labels)
lrr2 = mrca(ing + serk)
members = {n.taxon.label for n in lrr2.leaf_iter()}
bad = [f for f in far if f in members]
if bad: sys.exit(f"ERRO: grupo(s) externo(s) {bad} caiu(ram) DENTRO do clado LRRII -> arvore ampla nao separou a subfamilia")
n_ing, n_serk = mrca(ing), mrca(serk)
ing_set = {n.taxon.label for n in n_ing.leaf_iter()}
serk_set = {n.taxon.label for n in n_serk.leaf_iter()}
warn = []
if ing_set & serk_set: warn.append("SUBCLADOS NIK/CIK e SERK SE SOBREPOEM (nao monofileticos entre si)")
if any(s in ing_set for s in serk) or any(i in serk_set for i in ing): warn.append("query de um grupo dentro do MRCA do outro")

term = {l: (leaf[l].edge.length or 0.0) for l in members}
q1, _, q3 = statistics.quantiles(term.values(), n=4); lim = q3 + a.long_factor * (q3 - q1)
rows = []
for l in sorted(members):
    role = "ingroup" if l in ing_set else "serk" if l in serk_set else "other_lrrii"
    rows.append(dict(leaf=l, species=l.split("|")[0], role=role, length_aa=len(seqs[l]),
                     term_branch=round(term[l], 5), flag_long=term[l] > lim,
                     is_query=l in roles))
with open(a.out + "_report.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
with open(a.out + "_members.faa", "w") as fh:
    for r in rows: fh.write(f">{r['leaf']}\n{seqs[r['leaf']]}\n")
# cobertura por especie
cov = {}
for r in rows: cov.setdefault(r["species"], {}).setdefault(r["role"], 0); cov[r["species"]][r["role"]] += 1
with open(a.out + "_species_counts.tsv", "w") as fh:
    fh.write("species\tingroup\tserk\tother_lrrii\n")
    for sp in sorted(cov): fh.write(f"{sp}\t" + "\t".join(str(cov[sp].get(k, 0)) for k in ("ingroup", "serk", "other_lrrii")) + "\n")
with open(a.out + "_summary.txt", "w") as fh:
    fh.write(f"root_on\t{a.root_on}\nn_clade\t{len(rows)}\nn_ingroup\t{len(ing_set)}\nn_serk\t{len(serk_set)}\n"
             f"n_other_lrrii\t{sum(r['role']=='other_lrrii' for r in rows)}\n"
             f"support_lrr2\t{lrr2.label}\nsupport_ingroup\t{n_ing.label}\nsupport_serk\t{n_serk.label}\n"
             f"n_flag_long\t{sum(r['flag_long'] for r in rows)}\nwarnings\t{'; '.join(warn) or 'none'}\n")
    ath = [r["leaf"] for r in rows if r["species"] == "Arabidopsis_thaliana"]
    fh.write(f"arabidopsis_in_clade\t{len(ath)}\n" + "".join(f"  {x}\t{roles.get(x,'(proteoma)')}\n" for x in ath))
tree.write(path=a.out + "_rooted.nwk", schema="newick", suppress_rooting=True)
print(open(a.out + "_summary.txt").read(), file=sys.stderr)
if warn: sys.exit("ERRO: " + "; ".join(warn))
