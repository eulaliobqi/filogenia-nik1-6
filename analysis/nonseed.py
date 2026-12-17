from common import *
ref,side=rooted("full_near_trim")
ns=("Physcomitrium_patens","Selaginella_moellendorffii","Marchantia_polymorpha","Ceratopteris_richardii")
leaves=[l for l in roles if sp(l) in ns]
# para cada folha: menor clado com >=1 outra folha NAO-nonseed? mostra a irma mais proxima e o suporte
byid={x.taxon.label:x for x in ref.leaf_node_iter()}
for s in ns:
    print("==",s)
    for l in sorted(x for x in leaves if sp(x)==s):
        n=byid[l]; p=n.parent_node
        while p is not None and len({sp(x) for x in labels(p)}-set(ns))==0: p=p.parent_node
        sis=labels(p) if p else set()
        cats=collections.Counter(roles[x] for x in sis if sp(x) not in ns)
        print(l.split("|")[1], "nearest non-nonseed clade:", len(sis), dict(cats), p.label if p else None)
