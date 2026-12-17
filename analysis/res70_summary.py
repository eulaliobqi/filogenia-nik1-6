"""Resumo do PHYLO 70% (corrida adotada p/ artigo). Rodar na raiz de filogenia/."""

import csv, dendropy, collections, warnings

warnings.filterwarnings("ignore")

B="res70/results_full"

roles={r["leaf"]:r["role"] for r in csv.DictReader(open(f"{B}/04_final_set/roles.tsv"),delimiter="\t")}

sp=lambda l:l.split("|")[0]

t=dendropy.Tree.get(path=f"{B}/05_trees/full_near_trim/full_near_trim.treefile",schema="newick",preserve_underscores=True,rooting="force-rooted")

lab=lambda n:frozenset(x.taxon.label for x in n.leaf_iter())

import sys; sys.path.insert(0,"bin")

from support_reroot import reroot_keep_support

ing=frozenset(l for l,r in roles.items() if r=="ingroup" and l in {x.taxon.label for x in t.leaf_node_iter()})

allt=frozenset(x.taxon.label for x in t.leaf_node_iter())

edge=None

for n in t.postorder_node_iter():

    if n.is_leaf() or n.parent_node is None: continue

    q=lab(n)

    if q==ing or (allt-q)==ing: edge=n.edge;break

print("clado ingroup monofilético (split exato):",edge is not None, "n=",len(ing))

reroot_keep_support(t,edge)
def mrca(labels_):
    g=set(labels_); best=None
    for n in t.postorder_node_iter():
        if g<=lab(n):
            best=n;break
    return best

def sup(n):

    try:a,b=n.label.split("/");return a,b

    except Exception:return None,None

AT=lambda n:f"Arabidopsis_thaliana|{n}"

ids={k:AT(v) for k,v in dict(N1="NIK1_CIK5",N2="NIK2_CIK6",N3="NIK3_CIK1",N4="NIK4_CIK4",N5="NIK5_CIK2",N6="NIK6_CIK3").items()}

# linhagens por MRCA de ortÃ³logos (matriz)

M={r["species"]:r for r in csv.DictReader(open(f"{B}/07_orthologs/iqtree_matrix.tsv"),delimiter="\t")}

allleaves={l.taxon.label for l in t.leaf_node_iter()}

def leaves_of(col,sps=None):

    out=[]

    for s,r in M.items():

        if sps and s not in sps: continue

        for g in r[col].split(";"):

            if g!="-":

                m=[l for l in allleaves if l.startswith(s+"|") and l.split("|")[1]==g]

                out+=[x for x in m if roles[x]=='ingroup']

    return out

L={}

for k,c in dict(N12=["NIK1_CIK5","NIK2_CIK6"],N3=["NIK3_CIK1"],N4=["NIK4_CIK4"],N56=["NIK5_CIK2","NIK6_CIK3"]).items():

    L[k]=sorted(set(sum([leaves_of(x) for x in c],[])))

for k,v in L.items():

    n=mrca(v); s=lab(n)

    R=collections.Counter(roles[x] for x in s)

    print(k,"n_ort=",len(v),"| MRCA folhas=",len(s),dict(R),"| SH-aLRT/UFBoot=",sup(n))

for a,b in (("N3","N4"),("N12","N56")):

    n=mrca(L[a]+L[b]); print(a,"+",b,"MRCA",len(lab(n)),sup(n))

n=mrca(L["N12"]+L["N3"]+L["N4"]+L["N56"]); print("clado NIK",len(lab(n)),sup(n),collections.Counter(sp(x) for x in lab(n)).__len__(),"especies")

# distribuiÃ§Ã£o

grp={r["species"]:r["group"] for r in csv.DictReader(open("res70/assets_species70.csv"))}

print("\nCÃ³pias NIK por espÃ©cie (ortÃ³logos distintos por coluna):")

distN34=[s for s,r in M.items() if r["NIK3_CIK1"]!="-" and r["NIK4_CIK4"]!="-" and set(r["NIK3_CIK1"].split(";")).isdisjoint(r["NIK4_CIK4"].split(";"))]

distN12=[s for s,r in M.items() if r["NIK1_CIK5"]!="-" and r["NIK2_CIK6"]!="-" and set(r["NIK1_CIK5"].split(";")).isdisjoint(r["NIK2_CIK6"].split(";"))]

distN56=[s for s,r in M.items() if r["NIK5_CIK2"]!="-" and r["NIK6_CIK3"]!="-" and set(r["NIK5_CIK2"].split(";")).isdisjoint(r["NIK6_CIK3"].split(";"))]

has=lambda c:[s for s,r in M.items() if r[c]!="-"]

print("especies na matriz:",len(M))

print("NIK3 e NIK4 distintos:",len(distN34),"| ausentes de NIK4:",[s for s in M if M[s]['NIK4_CIK4']=='-'],"| ausentes NIK3:",[s for s in M if M[s]['NIK3_CIK1']=='-'])

print("NIK1 e NIK2 distintos:",len(distN12),distN12)

print("NIK5 e NIK6 distintos:",distN56,"| sem NIK5/6:",[s for s in M if M[s]['NIK5_CIK2']=='-'])

print("grupos nas distN12:",collections.Counter(grp.get(s) for s in distN12))

print("\nNÃ£o-sementes/charÃ³fitas com folhas no clado:")

ns=[s for s,g in grp.items() if g not in("angiosperm","eudicot","monocot","ANA","basal_angiosperm") ]

print(sorted(set(grp.values())))

cnt=collections.Counter((sp(l),roles[l]) for l in allleaves if grp.get(sp(l)) in ("bryophyte","lycophyte","fern","charophyte","liverwort","moss"))

for k,v in sorted(cnt.items()): print(" ",k,v)

print("\n== SERK / outras / não-sementes (árvore ML 70%) ==")
serk=frozenset(l for l,r in roles.items() if r=="serk" and l in allt)
oth=frozenset(l for l,r in roles.items() if r=="other_lrrii" and l in allt)
def split(S):
    for n in t.postorder_node_iter():
        if n.is_leaf() or n.parent_node is None: continue
        if lab(n)==S or (allt-lab(n))==S: return n.label
    return None
print("SERK n=",len(serk),"split exato:",split(serk), "| outras n=",len(oth),"split exato:",split(oth))
nm=mrca(serk); print("MRCA SERK:",len(lab(nm)),dict(collections.Counter(roles[x] for x in lab(nm))),nm.label)
byid={x.taxon.label:x for x in t.leaf_node_iter()}
ns=("Physcomitrium_patens","Selaginella_moellendorffii","Marchantia_polymorpha","Ceratopteris_richardii")
for s in ns:
    for l in sorted(x for x in allt if sp(x)==s):
        n=byid[l];p=n.parent_node
        while p is not None and len({sp(x) for x in lab(p)}-set(ns))==0: p=p.parent_node
        sis=lab(p) if p else set()
        print(" ",l.split("|")[1],roles[l],"-> clado c/ nao-nonseed:",len(sis),dict(collections.Counter(roles[x] for x in sis if sp(x) not in ns)),p.label if p else None)
