from common import *
t,side=rooted("full_near_trim")
print(len(side))
ing={l for l,r in roles.items() if r=="ingroup"}
nodes={l.taxon.label:l for l in t.leaf_node_iter()}
ingn=None
for n in t.postorder_node_iter():
    if not n.is_leaf() and labels(n)==ing: ingn=n
print("ing node",ingn.label if ingn else None)
q={x:qleaf(x) for x in QUERY}
def show(n,d=0):
    s=labels(n); sp_=len({sp(l) for l in s}); qs=[k for k,v in q.items() if v in s]
    print("  "*d,n.label,len(s),"sp",sp_,qs)
    if d<7 and len(s)>4:
        for c in n.child_node_iter():
            if not c.is_leaf(): show(c,d+1)
show(ingn)
print("----")
for n in t.postorder_node_iter():
    if not n.is_leaf() and n.label=="100/100" and len(labels(n))==196:
        for c in n.child_node_iter(): print(len(labels(c)), c.label, sorted(labels(c))[:12] if len(labels(c))<12 else "")
