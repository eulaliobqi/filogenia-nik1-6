from common import *
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Wedge
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":7,"pdf.fonttype":42})
G={k:frozenset(v) for k,v in json.load(open("analysis/groups.json")).items()}
COL={"NIK1/2":"#c0392b","NIK5/6":"#e67e22","NIK3":"#1e8449","NIK4":"#7d3c98"}
grp={r["species"]:r["group"] for r in csv.DictReader(open("res85/assets/species.csv"))}
GC={"ANA":"#1abc9c","monocot":"#f1c40f","basal_eudicot":"#a04000","other_eudicot":"#d98880","rosid":"#2980b9","asterid":"#7f8c8d"}
ref,side=rooted("full_near_trim")
ing=G["NIK (clado)"]
node=[n for n in ref.postorder_node_iter() if not n.is_leaf() and labels(n)==ing][0]
sub=dendropy.Tree(seed_node=node); sub.is_rooted=True
leaves=list(sub.leaf_node_iter()); N=len(leaves)
ang={}; 
for i,l in enumerate(leaves): ang[l]=2*np.pi*i/N
dep={}
for n in sub.preorder_node_iter(): dep[n]=(dep[n.parent_node] if n.parent_node else 0)+((n.edge_length or 0) if n is not sub.seed_node else 0)
for n in sub.postorder_node_iter():
    if not n.is_leaf(): ang[n]=np.mean([ang[c] for c in n.child_node_iter()])
R=max(dep[l] for l in leaves)
fig=plt.figure(figsize=(7.2,7.4)); ax=fig.add_subplot(111,polar=True)
def cl(l):
    for k in COL:
        if l in G[k]: return k
for n in sub.preorder_node_iter():
    if n.parent_node is not None:
        c = COL.get(cl(n.leaf_nodes()[0].taxon.label)) if len({cl(x.taxon.label) for x in n.leaf_iter()})==1 else "#444"
        ax.plot([ang[n],ang[n]],[dep[n.parent_node],dep[n]],color=c,lw=.7) if False else None
        ax.plot([ang[n],ang[n]],[dep[n.parent_node],dep[n]],color=c,lw=.7)
    if not n.is_leaf():
        a=[ang[c] for c in n.child_node_iter()]; th=np.linspace(min(a),max(a),30)
        ax.plot(th,[dep[n]]*30,color="#444",lw=.6)
for l in leaves:
    s=sp(l.taxon.label)
    ax.bar(ang[l],0.03,bottom=R*1.02,width=2*np.pi/N,color=GC.get(grp.get(s),"#999"),linewidth=0)
    if l.taxon.label.startswith("Arabidopsis_thaliana|NIK"):
        ax.text(ang[l],R*1.12,l.taxon.label.split("|")[1],fontsize=6.5,fontweight="bold",rotation=np.degrees(ang[l])-0 if ang[l]<np.pi else np.degrees(ang[l])+180,ha="left" if ang[l]<np.pi else "right",va="center",rotation_mode="anchor")
# rotulos de suporte nos 6 nos principais
for n in sub.postorder_node_iter():
    if n.is_leaf() or n is sub.seed_node or not n.label: continue
    labset=labels(n)
    for k in list(COL)+[]:
        if labset==G[k] or labset==G.get("NIK3+NIK4") or labset==G.get("NIK1/2+NIK5/6"):
            a,b=sup(n.label); ax.text(ang[n],dep[n]+R*.015,f"{b:.0f}",fontsize=5.5,ha="center",va="bottom",color="#000",bbox=dict(fc="w",ec="none",pad=.3,alpha=.8))
            break
ax.set_ylim(0,R*1.2); ax.set_yticks([]); ax.set_xticks([]); ax.spines["polar"].set_visible(False)
leg=[Patch(color=c,label=k) for k,c in COL.items()]+[Patch(color=c,label=k.replace("_"," ")) for k,c in GC.items()]
ax.legend(handles=leg,loc="lower center",bbox_to_anchor=(.5,-.17),ncol=5,fontsize=6.3,frameon=False,title="ramos: linhagem  ·  anel externo: grupo taxonômico",title_fontsize=6.5)
ax.set_title("Clado NIK/CIK (187 sequências, 26 espécies de angiospermas)\nUFBoot2 nos nós das linhagens",fontsize=8,pad=38)
fig.savefig("figures_85/fig4_clado_NIK_circular.png",dpi=300,bbox_inches="tight"); fig.savefig("figures_85/fig4_clado_NIK_circular.pdf",bbox_inches="tight")
