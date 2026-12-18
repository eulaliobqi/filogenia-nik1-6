"""Fig. 5 — comparação PHYLO 85% x 70%. Rodar na raiz de filogenia/."""
import csv, dendropy, warnings, pathlib
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
from dendropy.calculate import treecompare
warnings.filterwarnings("ignore")
R={"85":pathlib.Path("res85/results_full"),"70":pathlib.Path("res70/results_full")}
MATS=["full_near_trim","full_near_muscle_trim","full_far_trim","full_far_muscle_trim","full_far_raw","ecd_near_trim","ecd_near_muscle_trim","kin_near_trim","kin_near_muscle_trim","kin_far_trim","kin_far_muscle_trim"]
SHORT=["full\nnear","full\nnear\nMUSCLE","full\nfar","full\nfar\nMUSCLE","full\nfar raw","ECD\nnear","ECD\nnear\nMUSCLE","kin\nnear","kin\nnear\nMUSCLE","kin\nfar","kin\nfar\nMUSCLE"]
AT=lambda n:f"Arabidopsis_thaliana|{n}"
N={k:AT(v) for k,v in dict(N1="NIK1_CIK5",N2="NIK2_CIK6",N3="NIK3_CIK1",N4="NIK4_CIK4",N5="NIK5_CIK2",N6="NIK6_CIK3").items()}
SERK=[AT(x) for x in("SERK1","SERK2","SERK3_BAK1","SERK4_BKK1","SERK5")]
G={"Clado NIK/CIK":([N[k] for k in N],SERK),
   "NIK3 + NIK4":([N["N3"],N["N4"]],[N[k] for k in("N1","N2","N5","N6")]+SERK),
   "NIK1/2 + NIK5/6":([N[k] for k in("N1","N2","N5","N6")],[N["N3"],N["N4"]]+SERK)}
def tree(r,m): return dendropy.Tree.get(path=str(R[r]/f"05_trees/{m}/{m}.treefile"),schema="newick",preserve_underscores=True,rooting="force-rooted")
def mrca(t,g):
    g=set(g)
    for n in t.postorder_node_iter():
        s={l.taxon.label for l in n.leaf_iter()}
        if g<=s: return n,s
def support(t,ing,forb):
    n,s=mrca(t,ing)
    if s&set(forb): return np.nan
    try: return float(n.label.split("/")[1])
    except Exception: return np.nan
T={r:{m:tree(r,m) for m in MATS} for r in R}
U={g:{r:[support(T[r][m],*G[g]) for m in MATS] for r in R} for g in G}
nrf=[]
for m in MATS:
    a,b=T["85"][m].clone(1),T["70"][m].clone(1)
    sh={l.taxon.label for l in a.leaf_node_iter()}&{l.taxon.label for l in b.leaf_node_iter()}
    ns=dendropy.TaxonNamespace(sorted(sh))
    for t in(a,b): t.retain_taxa_with_labels(sh);t.migrate_taxon_namespace(ns);t.is_rooted=False;t.encode_bipartitions()
    nrf.append(treecompare.symmetric_difference(a,b)/(2*(len(sh)-3)))
def summ(r):
    d=dict(l.split("\t") for l in open(R[r]/"03_clade/clade_summary.txt").read().splitlines()[:6] if "\t" in l)
    return [int(d["n_ingroup"]),int(d["n_serk"]),int(d["n_other_lrrii"])]
C={r:summ(r) for r in R}
col={"85":"#7a8fa6","70":"#c8553d"}
fig=plt.figure(figsize=(10,11)); gs=fig.add_gridspec(5,3,height_ratios=[1,1,1,0.05,1.15],hspace=0.8,wspace=0.3)
x=np.arange(len(MATS)); w=0.38
for i,g in enumerate(G):
    ax=fig.add_subplot(gs[i,:])
    for j,r in enumerate(("85","70")):
        ax.bar(x+(j-.5)*w,np.nan_to_num(np.array(U[g][r])),w,color=col[r],label=f"BUSCO ≥ {r}%")
    ax.axhline(95,ls=":",c="k",lw=.8); ax.set_ylim(0,108); ax.set_xticks(x); ax.set_xticklabels(SHORT,fontsize=7); ax.set_ylabel("UFBoot")
    ax.set_title(("A. " if i==0 else "")+g,loc="left",fontsize=10,fontweight="bold")
    ax.spines[["top","right"]].set_visible(False)
    if i==0: ax.legend(ncol=2,fontsize=8,loc="lower right",bbox_to_anchor=(1,1.02),frameon=False)
b=fig.add_subplot(gs[4,:2]); c=fig.add_subplot(gs[4,2])
b.bar(x,nrf,color="#555"); b.set_xticks(x); b.set_xticklabels(SHORT,fontsize=7); b.set_ylabel("RF normalizado (85 × 70)")
b.set_title("B. Distância entre as árvores das duas corridas",loc="left",fontsize=10,fontweight="bold")
lab=["NIK/CIK","SERK","outras\nLRR-II"]; xx=np.arange(3)
for j,r in enumerate(("85","70")):
    c.bar(xx+(j-.5)*w,C[r],w,color=col[r],label=f"{r}%")
    for k,v in enumerate(C[r]): c.text(k+(j-.5)*w,v+3,str(v),ha="center",fontsize=8)
c.set_xticks(xx); c.set_xticklabels(lab,fontsize=8); c.set_ylabel("sequências no clado"); c.legend(frameon=False,fontsize=8)
c.set_title("C. Composição do clado",loc="left",fontsize=10,fontweight="bold")
for a in(b,c): a.spines[["top","right"]].set_visible(False)
fig.savefig("figures_70/fig4_comparacao_85_70.png",dpi=250,bbox_inches="tight")
