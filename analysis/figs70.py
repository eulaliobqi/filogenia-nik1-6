"""Figuras 1-3 da corrida ADOTADA (BUSCO >= 70%) + figura comparativa. Rodar na raiz de filogenia/ (python analysis/figs70.py)."""
import csv, collections, itertools, sys, warnings, pathlib
import dendropy, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from dendropy.calculate import treecompare
sys.path.insert(0, "bin"); from support_reroot import reroot_keep_support
warnings.filterwarnings("ignore")
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":0.6})
B = pathlib.Path("res70/results_full"); OUT = pathlib.Path("figures_70"); OUT.mkdir(exist_ok=True)
MATS = ["full_near_trim","full_near_muscle_trim","full_far_trim","full_far_muscle_trim","full_far_raw","ecd_near_trim","ecd_near_muscle_trim","kin_near_trim","kin_near_muscle_trim","kin_far_trim","kin_far_muscle_trim"]
roles = {r["leaf"]: r["role"] for r in csv.DictReader(open(B/"04_final_set/roles.tsv"), delimiter="\t")}
sp = lambda l: l.split("|")[0]
def load(m): return dendropy.Tree.get(path=str(B/f"05_trees/{m}/{m}.treefile"), schema="newick", preserve_underscores=True, rooting="force-rooted")
labs = lambda n: frozenset(x.taxon.label for x in n.leaf_iter())
def sup(n):
    try: a,b = n.label.split("/"); return float(a), float(b)
    except Exception: return None, None
def find_split(t, S):
    allt = frozenset(x.taxon.label for x in t.leaf_node_iter()); S = frozenset(S) & allt
    for n in t.postorder_node_iter():
        if n.is_leaf() or n.parent_node is None: continue
        q = labs(n)
        if q == S or (allt-q) == S: return n
    return None
def mrca(t, g):
    g = set(g)
    for n in t.postorder_node_iter():
        if g <= labs(n): return n
# ---- grupos (por MRCA dos ortologos na arvore de referencia)
ref = load("full_near_trim"); allt = frozenset(x.taxon.label for x in ref.leaf_node_iter())
ing = frozenset(l for l,r in roles.items() if r=="ingroup" and l in allt)
reroot_keep_support(ref, find_split(ref, ing).edge)
M = {r["species"]: r for r in csv.DictReader(open(B/"07_orthologs/iqtree_matrix.tsv"), delimiter="\t")}
def orth(cols):
    out=[]
    for s,r in M.items():
        for c in cols:
            for g in r[c].split(";"):
                if g!="-": out += [l for l in allt if l.startswith(s+"|") and l.split("|",1)[1]==g and roles[l]=="ingroup"]
    return sorted(set(out))
LIN = {"NIK1/2":["NIK1_CIK5","NIK2_CIK6"],"NIK3":["NIK3_CIK1"],"NIK4":["NIK4_CIK4"],"NIK5/6":["NIK5_CIK2","NIK6_CIK3"]}
G = {k: labs(mrca(ref, orth(c))) for k,c in LIN.items()}
G["NIK (clado)"] = ing; G["SERK"] = frozenset(l for l,r in roles.items() if r=="serk" and l in allt)
G["SERK*"] = labs(mrca(ref, G["SERK"]))
G["NIK3+NIK4"] = labs(mrca(ref, orth(["NIK3_CIK1","NIK4_CIK4"]))); G["NIK1/2+NIK5/6"] = labs(mrca(ref, orth(["NIK1_CIK5","NIK2_CIK6","NIK5_CIK2","NIK6_CIK3"])))
COL = {"NIK1/2":"#c0392b","NIK5/6":"#e67e22","NIK3":"#1e8449","NIK4":"#7d3c98","SERK":"#7f8c8d","LRR-II de não-sementes":"#85c1e9","NIK-other":"#555"}
def cls(l):
    for k in ("NIK1/2","NIK5/6","NIK3","NIK4"):
        if l in G[k]: return k
    if l in G["SERK"]: return "SERK"
    if l in ing: return "NIK-other"
    return "LRR-II de não-sementes"
# ---- Fig 1
collapse = lambda n: (not n.is_leaf()) and len({cls(l) for l in labs(n)})==1
depth={}
for n in ref.preorder_node_iter(): depth[n]=(depth[n.parent_node] if n.parent_node else 0)+(n.edge_length or 0)
ypos={}; cnt=[0]
def layout(n):
    if n.is_leaf() or collapse(n): ypos[n]=cnt[0]; cnt[0]+=1; return
    for c in sorted(n.child_node_iter(), key=lambda c:-len(labs(c))): layout(c)
    ypos[n]=np.mean([ypos[c] for c in n.child_node_iter()])
layout(ref.seed_node)
fig,ax=plt.subplots(figsize=(7.2,5.2))
def draw(n):
    x0=depth[n]
    if n.is_leaf() or collapse(n):
        c=list({cls(l) for l in labs(n)})[0]; xm=max(depth[l] for l in n.leaf_iter())
        h=0.45*min(1+np.log2(len(labs(n)))/2.2,3.2)
        ax.add_patch(Polygon([[x0,ypos[n]],[xm,ypos[n]-h/2],[xm,ypos[n]+h/2]],closed=True,fc=COL[c],ec="none",alpha=.9))
        ax.text(xm+0.012,ypos[n],f"{c}  (n = {len(labs(n))}; {len({sp(l) for l in labs(n)})} esp.)",va="center",fontsize=7.5 if c.startswith(("NIK","SERK")) else 6.2,fontweight="bold" if c.startswith("NIK") else "normal"); return
    ys=[]
    for ch in n.child_node_iter():
        ax.plot([depth[n],depth[ch]],[ypos[ch],ypos[ch]],color="k",lw=.8); draw(ch); ys.append(ypos[ch])
    ax.plot([depth[n],depth[n]],[min(ys),max(ys)],color="k",lw=.8)
    for ch in n.child_node_iter():
        a,b=sup(ch)
        if b is not None and not ch.is_leaf() and len(labs(ch))>=5:
            ax.text(depth[ch]-0.004,ypos[ch]+0.12,f"{a:.0f}/{b:.0f}",fontsize=5.6,ha="right",va="bottom",color="#c0392b" if b<80 else "k")
draw(ref.seed_node)
ax.set_ylim(cnt[0]-0.3,-0.9); ax.set_xlim(-0.02,max(depth.values())+0.9); ax.axis("off")
ax.plot([0,0.2],[cnt[0]-0.1]*2,"k",lw=1); ax.text(0.1,cnt[0]+0.25,"0,2 subst./sítio",ha="center",fontsize=6.5)
fig.tight_layout(); fig.savefig(OUT/"fig1_arvore_colapsada.png",dpi=300); plt.close(fig)
# ---- Fig 2
grp={r["species"]:r["group"] for r in csv.DictReader(open("res70/assets_species70.csv"))}
order=["charophyte","bryophyte","lycophyte","fern","ANA","monocot","basal_eudicot","other_eudicot","rosid","asterid"]
lin=["NIK1/2","NIK5/6","NIK3","NIK4","SERK"]
c2=collections.defaultdict(collections.Counter)
for l in allt: c2[sp(l)][cls(l)]+=1
sl=sorted(grp,key=lambda s:(order.index(grp[s]),s))
Mx=np.array([[c2[s][k] for k in lin] for s in sl],float)
fig,ax=plt.subplots(figsize=(4.6,8.4)); im=ax.imshow(np.minimum(Mx,12),cmap="YlOrRd",vmin=0,vmax=12,aspect="auto")
for i in range(Mx.shape[0]):
    for j in range(Mx.shape[1]): ax.text(j,i,int(Mx[i,j]),ha="center",va="center",fontsize=6.5,color="white" if Mx[i,j]>=8 else "k")
ax.set_xticks(range(5)); ax.set_xticklabels(lin,rotation=40,ha="left"); ax.xaxis.tick_top()
ax.set_yticks(range(len(sl))); ax.set_yticklabels([s.replace("_"," ") for s in sl],fontstyle="italic",fontsize=6.8)
prev=None
for i,s in enumerate(sl):
    if grp[s]!=prev:
        if prev is not None: ax.axhline(i-.5,color="k",lw=.7)
        ax.text(4.55,i-.42,grp[s].replace("_"," "),fontsize=5.8,va="top",color="#555",style="italic",clip_on=False); prev=grp[s]
cb=fig.colorbar(im,ax=ax,orientation="horizontal",fraction=.025,pad=.02,shrink=.7); cb.set_label("cópias (≥ 12 saturado)",fontsize=6.5); cb.ax.tick_params(labelsize=6)
fig.subplots_adjust(left=.36,right=.8); fig.savefig(OUT/"fig2_distribuicao_especies.png",dpi=300); plt.close(fig)
# ---- Fig 3: suporte por matriz + RF
TR={m:load(m) for m in MATS}
keys=["NIK (clado)","SERK*","NIK3+NIK4","NIK1/2+NIK5/6","NIK3","NIK4","NIK1/2","NIK5/6"]
A=np.full((len(MATS),len(keys)),np.nan); P=np.zeros(A.shape,bool)
for i,m in enumerate(MATS):
    for j,k in enumerate(keys):
        n=find_split(TR[m],G[k])
        if n is not None and frozenset(G[k])&frozenset(x.taxon.label for x in TR[m].leaf_node_iter())==frozenset(G[k])&frozenset(x.taxon.label for x in TR[m].leaf_node_iter()):
            P[i,j]=True; A[i,j]=sup(n)[1] if sup(n)[1] is not None else np.nan
shared=frozenset.intersection(*[frozenset(x.taxon.label for x in t.leaf_node_iter()) for t in TR.values()])
tns=dendropy.TaxonNamespace(sorted(shared)); C={}
for m,t in TR.items():
    c=t.clone(1); c.retain_taxa_with_labels(shared); c.migrate_taxon_namespace(tns); c.is_rooted=False; c.encode_bipartitions(); C[m]=c
nrf=np.array([[treecompare.symmetric_difference(C[a],C[b])/(2*(len(shared)-3)) for b in MATS] for a in MATS])
lab={"full_near_trim":"completa · MAFFT · near","full_near_muscle_trim":"completa · MUSCLE · near","full_far_trim":"completa · MAFFT · far (trim)","full_far_muscle_trim":"completa · MUSCLE · far","full_far_raw":"completa · MAFFT · far (sem trim)","ecd_near_trim":"ECD · near · MAFFT","ecd_near_muscle_trim":"ECD · near · MUSCLE","kin_near_trim":"quinase · near · MAFFT","kin_near_muscle_trim":"quinase · near · MUSCLE","kin_far_trim":"quinase · far · MAFFT","kin_far_muscle_trim":"quinase · far · MUSCLE"}
fig,axs=plt.subplots(1,2,figsize=(8.2,4.4)); ax=axs[0]; cm=plt.get_cmap("Blues").copy(); cm.set_bad("white")
ax.imshow(np.where(P,A,np.nan),cmap=cm,vmin=40,vmax=100,aspect="auto")
for i in range(len(MATS)):
    for j in range(len(keys)):
        if not P[i,j]: ax.text(j,i,"✕",ha="center",va="center",fontsize=8,color="#c0392b")
        elif not np.isnan(A[i,j]): ax.text(j,i,f"{A[i,j]:.0f}",ha="center",va="center",fontsize=6.5,color="white" if A[i,j]>=80 else "k")
ax.set_xticks(range(len(keys))); ax.set_xticklabels(keys,rotation=45,ha="right"); ax.set_yticks(range(len(MATS))); ax.set_yticklabels([f"{i+1}. {lab[m]}" for i,m in enumerate(MATS)],fontsize=6.8)
ax.axhline(4.5,color="k",lw=.6); ax.axhline(6.5,color="k",lw=.6); ax.set_title("A  UFBoot2 de divisões-chave (✕ = divisão ausente)",fontsize=8,loc="left")
ax=axs[1]; im=ax.imshow(nrf,cmap="viridis_r",vmin=0,vmax=.6)
for i in range(len(MATS)):
    for j in range(len(MATS)): ax.text(j,i,f"{nrf[i,j]*100:.0f}",ha="center",va="center",fontsize=5.5,color="w" if nrf[i,j]<.3 else "k")
ax.set_xticks(range(len(MATS))); ax.set_xticklabels([str(i+1) for i in range(len(MATS))],fontsize=6.5); ax.set_yticks(range(len(MATS))); ax.set_yticklabels([str(i+1) for i in range(len(MATS))],fontsize=6.5)
ax.set_title(f"B  Distância RF normalizada (%) — {len(shared)} folhas comuns",fontsize=8,loc="left"); fig.colorbar(im,ax=ax,fraction=.046,pad=.03).ax.tick_params(labelsize=6)
fig.tight_layout(); fig.savefig(OUT/"fig3_robustez_matrizes.png",dpi=300); plt.close(fig)
with open(OUT/"fig3_dados.tsv","w") as f:
    f.write("matrix\t"+"\t".join(keys)+"\n")
    for m,r,p in zip(MATS,A,P): f.write(m+"\t"+"\t".join(("ausente" if not pp else ("NA" if np.isnan(a) else f"{a:.0f}")) for a,pp in zip(r,p))+"\n")
print({k:len(v) for k,v in G.items()}); print("ok",len(shared))
