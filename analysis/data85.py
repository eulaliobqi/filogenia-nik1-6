"""Extrai dos resultados PHYLO/BUSCO85: divisoes-chave, suporte por matriz, RF, distribuicao por especie."""
from common import *
import json, itertools
ref, side = rooted("full_near_trim")
ing = {l for l,r in roles.items() if r=="ingroup"}
serk = set(side)
def node_of(t, s):
    for n in t.postorder_node_iter():
        if not n.is_leaf() and labels(n)==frozenset(s): return n
q = {k: qleaf(k) for k in QUERY}
# subclados do ingroup, definidos pela arvore de referencia (por membros)
ingn = node_of(ref, ing)
kids = [c for c in ingn.child_node_iter()]
def descr(n):
    return [k for k,v in q.items() if v in labels(n)]
groups = {}
for c in kids:
    d = descr(c)
    if "NIK3_CIK1" in d: groups["NIK3+NIK4"] = labels(c)
    else: groups["NIK1/2+NIK5/6"] = labels(c)
for n in ref.postorder_node_iter():
    if n.is_leaf(): continue
    s = labels(n); d = descr(n)
    if d == ["NIK3_CIK1"] and len(s) > 20: groups["NIK3"] = s
    if d == ["NIK4_CIK4"] and len(s) > 20: groups["NIK4"] = s
    if set(d) == {"NIK1_CIK5","NIK2_CIK6"} and len(s) > 40: groups["NIK1/2"] = s
    if set(d) == {"NIK5_CIK2","NIK6_CIK3"} and len(s) > 20: groups["NIK5/6"] = s
groups = {"NIK (clado)": frozenset(ing), "SERK": frozenset(serk), **groups}
for k,v in groups.items(): print(k, len(v))
# sister do clado NIK na arvore de referencia
nonseed = {l for l in roles if sp(l) in ("Physcomitrium_patens","Selaginella_moellendorffii","Marchantia_polymorpha","Ceratopteris_richardii")}
groups["NIK + 6 nao-sementes"] = frozenset(ing | {l for l in labels(ref.seed_node) if False})
# ---- suporte por matriz
rows = []
trees = {}
for m in MATS:
    t = load(m); trees[m] = t
    allt = frozenset(l.taxon.label for l in t.leaf_node_iter())
    for g, s in groups.items():
        s2 = s & allt
        # tolera ausencia por so-gap: exige que o conjunto restante seja bipartição
        found = None
        for n in t.postorder_node_iter():
            if n.is_leaf() or n is t.seed_node: continue
            x = labels(n)
            if x == s2 or (allt - x) == s2: found = n; break
        # raiz arbitraria: o no raiz tem filhos que tambem sao bipartições; checa filhos
        if found is None:
            for c in t.seed_node.child_node_iter():
                if not c.is_leaf() and (labels(c) == s2 or allt - labels(c) == s2): found = c
        a, b = sup(found.label) if found is not None and found.label else (None, None)
        rows.append(dict(matrix=m, group=g, present=found is not None, shalrt=a, ufboot=b, n_missing=len(s)-len(s2)))
import csv as _c
with open("analysis/split_support_by_matrix.tsv","w",newline="") as f:
    w=_c.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t"); w.writeheader(); w.writerows(rows)
# ---- RF normalizado
ns = dendropy.TaxonNamespace()
T = {}
common = None
raw = {}
for m in MATS:
    t = dendropy.Tree.get(path=str(B/f"05_trees/{m}/{m}.treefile"), schema="newick", taxon_namespace=ns, preserve_underscores=True, rooting="force-unrooted")
    raw[m]=t
    ls = frozenset(l.taxon.label for l in t.leaf_node_iter())
    common = ls if common is None else common & ls
print("common leaves", len(common))
from dendropy.calculate import treecompare
for m,t in raw.items():
    t.retain_taxa_with_labels(common); t.encode_bipartitions()
nrf = {}
for a,b in itertools.product(MATS, MATS):
    d = treecompare.symmetric_difference(raw[a], raw[b])
    nrf[(a,b)] = d/(2*(len(common)-3))
with open("analysis/nrf.tsv","w") as f:
    f.write("matrix\t"+"\t".join(MATS)+"\n")
    for a in MATS: f.write(a+"\t"+"\t".join(f"{nrf[(a,b)]:.3f}" for b in MATS)+"\n")
# ---- suporte global
supp = {}
for m in MATS:
    v=[sup(n.label) for n in trees[m].postorder_node_iter() if not n.is_leaf() and n.label and n.parent_node is not None]
    v=[x for x in v if x[1] is not None]
    supp[m]=dict(n=len(v), ufb95=sum(x[1]>=95 for x in v)/len(v), ufb80=sum(x[1]>=80 for x in v)/len(v), sh80=sum(x[0]>=80 for x in v)/len(v))
json.dump(supp, open("analysis/global_support.json","w"), indent=1)
json.dump({k: sorted(v) for k,v in groups.items()}, open("analysis/groups.json","w"))
for m in MATS: print(m, {k:round(v,3) for k,v in supp[m].items()})
