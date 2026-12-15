#!/usr/bin/env python3
"""Chama ortologos de cada query NIK/CIK de Arabidopsis por sobreposicao de especies na arvore.
Um par (q, x) e ortologo se o MRCA e uma ESPECIACAO, i.e. os conjuntos de especies dos dois ramos
filhos (o que contem q e o que contem x) sao disjuntos; caso contrario e duplicacao (paralogos).
Um gene que e ortologo de >1 query e reportado como co-ortologo (NAO e forcado a um unico NIKn).
--root-mode serk: poda grupos externos distantes e enraiza acima do MRCA dos SERK; given: usa a raiz do arquivo."""
import argparse, csv, sys
import dendropy
from support_reroot import reroot_keep_support   # reenraiza sem deslocar os suportes

ap = argparse.ArgumentParser()
ap.add_argument("--tree", required=True); ap.add_argument("--roles", required=True)
ap.add_argument("--root-mode", choices=["serk", "given"], default="serk")
ap.add_argument("--out", default="orthologs"); a = ap.parse_args()

role = {r["leaf"]: r["role"] for r in csv.DictReader(open(a.roles), delimiter="\t")}
rooting = "force-rooted" if a.root_mode == "given" else "force-unrooted"
tree = dendropy.Tree.get(path=a.tree, schema="newick", preserve_underscores=True, rooting=rooting)
far = [l for l, r in role.items() if r == "far"]
present_far = [l for l in far if tree.find_node_with_taxon_label(l)]
if present_far: tree.prune_taxa_with_labels(present_far)
tree.encode_bipartitions()
changes = []
if a.root_mode == "serk":
    # o clado SERK e definido PELA PROPRIA ARVORE: menor lado de aresta que contem as 5 SERK de Arabidopsis
    # e nenhuma NIK/CIK de Arabidopsis. Os papeis vindos da arvore ampla sao corrigidos (e registrados).
    serk_q = [l for l in role if l.startswith("Arabidopsis_thaliana|SERK")]
    nik_q = [l for l in role if l.startswith("Arabidopsis_thaliana|NIK")]
    alll = {n.taxon.label for n in tree.leaf_node_iter()}
    best = None
    for n in tree.postorder_node_iter():
        if n.parent_node is None: continue
        ls = {x.taxon.label for x in n.leaf_iter()}
        for side in (ls, alll - ls):
            if set(serk_q) <= side and not (set(nik_q) & side) and (best is None or len(side) < len(best[0])):
                best = (side, n)
    if best is None:
        sys.exit("ERRO: as SERK de Arabidopsis nao formam clado separado das NIK/CIK de Arabidopsis nesta arvore")
    side, node = best
    for l in sorted(side):
        if role.get(l) != "serk": changes.append((l, role.get(l), "serk")); role[l] = "serk"
    for l in sorted(alll - side):
        if role.get(l) == "serk": changes.append((l, "serk", "other_lrrii")); role[l] = "other_lrrii"
    reroot_keep_support(tree, node.edge)
with open(a.out + "_role_changes.tsv", "w") as o:
    o.write("leaf\trole_arvore_ampla\trole_nesta_arvore\n")
    for l, r0, r1 in changes: o.write(f"{l}\t{r0}\t{r1}\n")
tree.encode_bipartitions()

species = {}
for n in tree.postorder_node_iter():
    species[n] = {n.taxon.label.split("|")[0]} if n.is_leaf() else set().union(*(species[c] for c in n.child_node_iter()))
CAND = ('ingroup', 'other_lrrii')   # other_lrrii = lado nao-SERK fora do MRCA dos NIK/CIK de Arabidopsis (ex.: ortologos basais)
queries = [l for l, r in role.items() if r == "ingroup" and l.startswith("Arabidopsis_thaliana|NIK")]
if len(queries) != 6: sys.exit(f"ERRO: esperava 6 queries NIK1-6, achei {len(queries)}")
leafnode = {n.taxon.label: n for n in tree.leaf_node_iter()}
orth = {}   # query -> {leaf: support_label}
for q in queries:
    cur, hits = leafnode[q], {}
    while cur.parent_node is not None:
        par = cur.parent_node
        for sib in par.child_node_iter():
            if sib is cur: continue
            if not (species[cur] & species[sib]):          # especiacao
                for lf in sib.leaf_iter(): hits[lf.taxon.label] = par.label or ""
        cur = par
    orth[q] = hits
by_leaf = {}
for q, h in orth.items():
    for lf in h: by_leaf.setdefault(lf, []).append(q.split("|")[1])
with open(a.out + "_by_query.tsv", "w") as o:
    o.write("query\tspecies\tortholog\trole\tsupport_at_mrca\tco_ortholog_of\n")
    for q in queries:
        for lf, sup in sorted(orth[q].items(), key=lambda kv: kv[0]):
            if role.get(lf) not in CAND: continue
            co = [x for x in by_leaf[lf] if x != q.split("|")[1]]
            o.write(f"{q.split('|')[1]}\t{lf.split('|')[0]}\t{lf}\t{role[lf]}\t{sup}\t{';'.join(co)}\n")
spp = sorted({l.split("|")[0] for l, r in role.items() if r in CAND})
with open(a.out + "_matrix.tsv", "w") as o:
    o.write("species\t" + "\t".join(q.split("|")[1] for q in queries) + "\n")
    for sp in spp:
        cells = []
        for q in queries:
            hit = [l.split("|")[1] for l in orth[q] if l.split("|")[0] == sp and role.get(l) in CAND]
            if q.split("|")[0] == sp: hit = [q.split("|")[1]] + hit   # a propria query
            cells.append(";".join(hit) or "-")
        o.write(sp + "\t" + "\t".join(cells) + "\n")
unassigned = [l for l, r in role.items() if r in CAND and l not in by_leaf and l not in queries]
with open(a.out + "_unassigned.tsv", "w") as o:
    o.write("leaf\tnote\n")
    for l in unassigned: o.write(f"{l}\tingroup sem ortologia por especiacao com nenhuma query (paralogo lineage-specific ou nao-Arabidopsis)\n")
print(f"queries={len(queries)} candidatos={sum(r in CAND for r in role.values())} sem_atribuicao={len(unassigned)}", file=sys.stderr)
