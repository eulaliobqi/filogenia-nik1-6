from common import *
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.linewidth":0.6,"pdf.fonttype":42})
G = {k:frozenset(v) for k,v in json.load(open("analysis/groups.json")).items()}
NONSEED_SP = ("Physcomitrium_patens","Selaginella_moellendorffii","Marchantia_polymorpha","Ceratopteris_richardii")
COL = {"NIK1/2":"#c0392b","NIK5/6":"#e67e22","NIK3":"#1e8449","NIK4":"#7d3c98",
       "SERK":"#7f8c8d","LRR-II de não-sementes":"#85c1e9","LRR-II de angiospermas":"#2e86c1","far":"#bbbbbb"}
def cls(l):
    for k in ("NIK1/2","NIK5/6","NIK3","NIK4"):
        if l in G[k]: return k
    if l in G["SERK"]: return "SERK"
    if l in G["NIK (clado)"]: return "NIK-other"
    if sp(l) in NONSEED_SP: return "LRR-II de não-sementes"
    if roles.get(l)=="far": return "far"
    return "LRR-II de angiospermas"
ref, side = rooted("full_near_trim")
# ---------- Fig 1: arvore colapsada ----------
def collapse(n):
    cs = {cls(l) for l in labels(n)}
    return len(cs)==1 and not n.is_leaf()
def lens(n): return n.edge_length or 0
# profundidade (distancia da raiz)
depth = {}
for n in ref.preorder_node_iter():
    depth[n] = (depth[n.parent_node] if n.parent_node else 0) + lens(n)
items = []   # (node, y, collapsed)
ypos = {}; counter=[0]
def layout(n):
    if n.is_leaf() or collapse(n):
        ypos[n]=counter[0]; counter[0]+=1; return
    for c in sorted(n.child_node_iter(), key=lambda c:-len(labels(c))): layout(c)
    ypos[n]=np.mean([ypos[c] for c in n.child_node_iter()])
layout(ref.seed_node)
fig, ax = plt.subplots(figsize=(7.2,5.2))
def meanleafdepth(n): return np.mean([depth[l]-0 for l in n.leaf_iter()])
def draw(n):
    x0 = depth[n]
    if n.is_leaf() or collapse(n):
        c = list({cls(l) for l in labels(n)})[0]
        xs = np.mean([depth[l] for l in n.leaf_iter()]); xm=max(depth[l] for l in n.leaf_iter())
        h = 0.45*min(1+np.log2(len(labels(n)))/2.2, 3.2)
        ax.add_patch(Polygon([[x0,ypos[n]],[xm,ypos[n]-h/2],[xm,ypos[n]+h/2]], closed=True, fc=COL.get(c,"#555"), ec="none", alpha=.9))
        nsp = len({sp(l) for l in labels(n)})
        ax.text(xm+0.012, ypos[n], f"{c}  (n={len(labels(n))}; {nsp} sp.)", va="center", fontsize=7.5 if c.startswith(("NIK","SERK")) else 6.2, fontweight="bold" if c.startswith("NIK") else "normal")
        return
    ys=[]
    for ch in n.child_node_iter():
        ax.plot([depth[n],depth[ch]],[ypos[ch],ypos[ch]],color="k",lw=.8)
        draw(ch); ys.append(ypos[ch])
    ax.plot([depth[n],depth[n]],[min(ys),max(ys)],color="k",lw=.8)
    for ch in n.child_node_iter():
        a,b = sup(ch.label) if ch.label else (None,None)
        if b is not None and not ch.is_leaf() and len(labels(ch))>=5:
            col = "#c0392b" if b<80 else "k"
            ax.text(depth[ch]-0.004, ypos[ch]+0.12, f"{a:.0f}/{b:.0f}", fontsize=5.6, ha="right", va="bottom", color=col)
draw(ref.seed_node)
ax.set_ylim(counter[0]-0.3,-0.9); ax.set_xlim(-0.02,max(depth.values())*1.0+0.9)
ax.axis("off")
sb = 0.2; ax.plot([0,sb],[counter[0]-0.1]*2,"k",lw=1); ax.text(sb/2,counter[0]+0.25,f"{sb} subst./sítio",ha="center",fontsize=6.5)
ax.set_title("Filogenia de máxima verossimilhança (Q.plant+R4; 424 sequências; raiz = SERKs)\nrótulos: SH-aLRT/UFBoot2 (vermelho: UFBoot < 80)",fontsize=8,loc="left")
fig.tight_layout(); fig.savefig("figures_85/fig1_arvore_colapsada.png",dpi=300); fig.savefig("figures_85/fig1_arvore_colapsada.pdf"); plt.close(fig)

# ---------- Fig 2: distribuicao por especie ----------
sps = list(csv.DictReader(open("res85/assets/species.csv")))
grp = {r["species"]:r["group"] for r in sps}
excl = ["Oryza_sativa","Dioscorea_rotundata","Solanum_tuberosum","Asparagus_officinalis","Chara_braunii"]
order = ["charophyte","bryophyte","lycophyte","fern","ANA","monocot","basal_eudicot","other_eudicot","rosid","asterid"]
lin = ["NIK1/2","NIK5/6","NIK3","NIK4","SERK"]
cnt = collections.defaultdict(lambda: collections.Counter())
for l in roles:
    cnt[sp(l)][cls(l)] += 1
present = sorted({sp(l) for l in roles})
species_list = sorted([s for s in grp if s in present or s in excl], key=lambda s:(order.index(grp[s]), s))
M = np.array([[cnt[s][k] if s in present else np.nan for k in lin] for s in species_list], float)
fig, ax = plt.subplots(figsize=(4.6,8.4))
cm = plt.get_cmap("YlOrRd").copy(); cm.set_bad("#e5e5e5")
im = ax.imshow(np.where(M==0, 0, np.minimum(M,12)), cmap=cm, vmin=0, vmax=12, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        if np.isnan(M[i,j]): ax.text(j,i,"–",ha="center",va="center",fontsize=6,color="#888")
        else: ax.text(j,i,int(M[i,j]),ha="center",va="center",fontsize=6.5,color="white" if M[i,j]>=8 else "k")
ax.set_xticks(range(len(lin))); ax.set_xticklabels(lin,rotation=40,ha="left"); ax.xaxis.tick_top()
ax.set_yticks(range(len(species_list)))
ax.set_yticklabels([f"{s.replace('_',' ')}"+("  (BUSCO<85%)" if s in excl else "") for s in species_list],fontstyle="italic",fontsize=6.8)
prev=None
for i,s in enumerate(species_list):
    if grp[s]!=prev:
        if prev is not None: ax.axhline(i-.5,color="k",lw=.7)
        ax.text(len(lin)-.45,i-.42,grp[s].replace("_"," "),fontsize=5.8,va="top",ha="left",color="#555",style="italic",clip_on=False)
        prev=grp[s]
ax.set_title("Número de cópias por linhagem e espécie",fontsize=8,pad=40,loc="left")
cb=fig.colorbar(im,ax=ax,orientation="horizontal",fraction=.025,pad=.02,shrink=.7); cb.set_label("cópias (≥12 saturado)",fontsize=6.5); cb.ax.tick_params(labelsize=6)
fig.subplots_adjust(right=.8); fig.savefig("figures_85/fig2_distribuicao_especies.png",dpi=300); fig.savefig("figures_85/fig2_distribuicao_especies.pdf"); plt.close(fig)
with open("analysis/copies_per_species.tsv","w") as f:
    f.write("species\tgroup\t"+"\t".join(lin)+"\n")
    for s,r in zip(species_list,M): f.write(f"{s}\t{grp[s]}\t"+"\t".join("NA" if np.isnan(x) else str(int(x)) for x in r)+"\n")

# ---------- Fig 3: robustez entre matrizes ----------
S = list(csv.DictReader(open("analysis/split_support_by_matrix.tsv"),delimiter="\t"))
keys = ["NIK (clado)","SERK","NIK3+NIK4","NIK1/2+NIK5/6","NIK3","NIK4","NIK1/2","NIK5/6"]
mats = MATS
lab = {"full_near_trim":"completa · MAFFT · near","full_near_muscle_trim":"completa · MUSCLE · near","full_far_trim":"completa · MAFFT · far (trim)",
       "full_far_muscle_trim":"completa · MUSCLE · far","full_far_raw":"completa · MAFFT · far (sem trim)","ecd_near_trim":"ECD · near · MAFFT","ecd_near_muscle_trim":"ECD · near · MUSCLE",
       "kin_near_trim":"quinase · near · MAFFT","kin_near_muscle_trim":"quinase · near · MUSCLE","kin_far_trim":"quinase · far · MAFFT","kin_far_muscle_trim":"quinase · far · MUSCLE"}
A = np.full((len(mats),len(keys)),np.nan); P = np.zeros_like(A,bool)
for r in S:
    if r["group"] in keys:
        i,j = mats.index(r["matrix"]), keys.index(r["group"])
        P[i,j]= r["present"]=="True"
        if P[i,j] and r["ufboot"]: A[i,j]=float(r["ufboot"])
nrf = np.array([[float(x) for x in l.split("\t")[1:]] for l in open("analysis/nrf.tsv").read().strip().split("\n")[1:]])
fig, axs = plt.subplots(1,2,figsize=(8.2,4.4),gridspec_kw=dict(width_ratios=[1.0,1.0]))
ax=axs[0]; cm2=plt.get_cmap("Blues").copy(); cm2.set_bad("white")
ax.imshow(np.where(P,A,np.nan),cmap=cm2,vmin=40,vmax=100,aspect="auto")
for i in range(len(mats)):
    for j in range(len(keys)):
        if not P[i,j]: ax.text(j,i,"✕",ha="center",va="center",fontsize=8,color="#c0392b")
        else: ax.text(j,i,f"{A[i,j]:.0f}",ha="center",va="center",fontsize=6.5,color="white" if A[i,j]>=80 else "k")
ax.set_xticks(range(len(keys))); ax.set_xticklabels(keys,rotation=45,ha="right"); ax.set_yticks(range(len(mats))); ax.set_yticklabels([f"{i+1}. {lab[m]}" for i,m in enumerate(mats)],fontsize=6.8)
ax.axhline(4.5,color="k",lw=.6); ax.axhline(6.5,color="k",lw=.6)
ax.set_title("A  UFBoot2 de divisões-chave (✕ = divisão ausente)",fontsize=8,loc="left")
ax=axs[1]
im=ax.imshow(nrf,cmap="viridis_r",vmin=0,vmax=.6)
for i in range(len(mats)):
    for j in range(len(mats)): ax.text(j,i,f"{nrf[i,j]*100:.0f}",ha="center",va="center",fontsize=5.5,color="w" if nrf[i,j]<.3 else "k")
ax.set_xticks(range(len(mats))); ax.set_xticklabels([str(i+1) for i in range(len(mats))],fontsize=6.5); ax.set_yticks(range(len(mats))); ax.set_yticklabels([f"{i+1}" for i in range(len(mats))],fontsize=6.5)
ax.set_title("B  Distância RF normalizada (%) — 420 folhas comuns",fontsize=8,loc="left")
fig.colorbar(im,ax=ax,fraction=.046,pad=.03).ax.tick_params(labelsize=6)
fig.tight_layout(); fig.savefig("figures_85/fig3_robustez_matrizes.png",dpi=300); fig.savefig("figures_85/fig3_robustez_matrizes.pdf"); plt.close(fig)
print("ok", len(species_list))
