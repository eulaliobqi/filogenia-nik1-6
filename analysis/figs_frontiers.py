"""Figuras em formato Frontiers (180 mm / 85 mm; Arial; paleta Okabe-Ito/seguras; PNG 600 dpi + 300 dpi + PDF vetorial + TIFF).
Rodar na raiz de filogenia/:  python analysis/figs_frontiers.py"""
import csv, collections, sys, warnings, pathlib, os
import dendropy, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Polygon, Rectangle
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from dendropy.calculate import treecompare
sys.path.insert(0, "bin"); from support_reroot import reroot_keep_support
warnings.filterwarnings("ignore")
MM = 1/25.4
plt.rcParams.update({"font.family":"Arial","font.size":7.5,"axes.linewidth":0.6,"pdf.fonttype":42,"ps.fonttype":42,
                     "xtick.major.width":0.6,"ytick.major.width":0.6,"xtick.major.size":2.5,"ytick.major.size":2.5,"svg.fonttype":"none"})
B = pathlib.Path("res70/results_full"); FIGLANG = os.environ.get("FIGLANG","pt"); OUT = pathlib.Path("figures_frontiers"+("_en" if FIGLANG=="en" else "")); OUT.mkdir(exist_ok=True)
TR_EN = [("Clado NIK/CIK (215 sequências; 30 angiospermas)","NIK/CIK clade (215 sequences; 30 angiosperms)"),
 ("Anel interno: linhagem · anel externo: grupo taxonômico\nPontas: inicial do gênero + 3 letras do epíteto\nNós: ● UFBoot2 ≥ 95 (cinza: 80–94)","Inner ring: lineage · outer ring: taxonomic group\nTips: genus initial + first 3 letters of epithet\nNodes: ● UFBoot2 ≥ 95 (gray: 80–94)"),
 ("(sem marcador: < 80)   Anel externo: grupo taxonômico","(no marker: < 80)   Outer ring: taxonomic group"),
 ("BUSCO completo (%) à direita; n = sequências no clado","Complete BUSCO (%) at right; n = sequences in clade"),
 ("Espécies elegíveis (BUSCO ≥ 70%)","Eligible species (BUSCO ≥ 70%)"),("Suporte UFBoot2 nos nós:","UFBoot2 support at nodes:"),
 ("Anel interno: linhagem","Inner ring: lineage"),("Grupo taxonômico","Taxonomic group"),("Linhagem","Lineage"),
 ("Número de cópias (≥ 10 saturado)","Copy number (≥ 10 saturated)"),("Matriz (Tabela 1)","Matrix (Table 1)"),
 ("RF normalizado (85 × 70)","Normalized RF (85 vs 70)"),("RF normalizado (%)","Normalized RF (%)"),("Sequências no clado","Sequences in clade"),
 ("0,2 substituições/sítio","0.2 substitutions/site"),("Outras eudicotiledôneas","Other eudicots"),("Eudicotiledôneas basais","Basal eudicots"),
 ("Outras\nLRR-II","Other\nLRR-II"),("Outras LRR-II","Other LRR-II"),("Clado NIK/CIK","NIK/CIK clade"),("Monocotiledôneas","Monocots"),
 ("Carófitas","Charophytes"),("Briófitas","Bryophytes"),("Licófita","Lycophyte"),("Samambaia","Fern"),("Rosídeas","Rosids"),("Astéridas","Asterids"),(" esp.)"," spp.)")]
def translate(fig):
    if FIGLANG!="en": return
    from matplotlib.text import Text
    for t in fig.findobj(Text):
        x=t.get_text()
        for pt,en in TR_EN: x=x.replace(pt,en)
        if x!=t.get_text(): t.set_text(x)
def save(fig, name):
    translate(fig)
    fig.savefig(OUT/f"{name}.png", dpi=600); fig.savefig(OUT/f"{name}_300dpi.png", dpi=300)
    fig.savefig(OUT/f"{name}.pdf"); fig.savefig(OUT/f"{name}.tiff", dpi=600, pil_kwargs={"compression":"tiff_lzw"}); plt.close(fig)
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
def mrca(t, g):
    g = set(g)
    for n in t.postorder_node_iter():
        if g <= labs(n): return n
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
LC = {"NIK1/2":"#D55E00","NIK5/6":"#E69F00","NIK3":"#009E73","NIK4":"#CC79A7","SERK":"#6E6E6E","Outras LRR-II":"#56B4E9"}
def cls(l):
    for k in ("NIK1/2","NIK5/6","NIK3","NIK4"):
        if l in G[k]: return k
    if l in G["SERK"]: return "SERK"
    if l in ing: return "NIK-other"
    return "Outras LRR-II"
LCOL = lambda c: LC.get(c, "#333333")
grp = {r["species"]:r["group"] for r in csv.DictReader(open("res70/assets_species70.csv"))}
GORD = ["charophyte","bryophyte","lycophyte","fern","ANA","monocot","basal_eudicot","other_eudicot","rosid","asterid"]
GNAME = {"charophyte":"Carófitas","bryophyte":"Briófitas","lycophyte":"Licófita","fern":"Samambaia","ANA":"ANA","monocot":"Monocotiledôneas","basal_eudicot":"Eudicotiledôneas basais","other_eudicot":"Outras eudicotiledôneas","rosid":"Rosídeas","asterid":"Astéridas"}
GC = {"charophyte":"#CFD8DC","bryophyte":"#6D4C41","lycophyte":"#A1887F","fern":"#D7CCC8","ANA":"#F2C14E","monocot":"#3A7CA5","basal_eudicot":"#7E57C2","other_eudicot":"#26A69A","rosid":"#C2185B","asterid":"#7CB342"}
busco = {r["species"]: float(r["complete"]) for r in csv.DictReader(open("res70/busco_summary.tsv"), delimiter="\t")}
inclade = {sp(l) for l in allt}
def abbr(s): g,e = s.split("_",1); return g[0]+e[:3]
def italic(s): return s.replace("_"," ")

# =============== arvore circular ===============
def circ(ax, root, R0=1.0, tiplab=None, ringw=0.045, gap_deg=14, sizes=(1.6,1.0), labsize=4.6, anchors=True):
    leaves=[]; 
    def order(n):
        if n.is_leaf(): leaves.append(n); return
        for c in sorted(n.child_node_iter(), key=lambda c:-len(labs(c))): order(c)
    order(root); N=len(leaves)
    start=np.deg2rad(90+gap_deg/2); span=np.deg2rad(360-gap_deg)
    th={l:start+span*i/(N-1) for i,l in enumerate(leaves)}
    depth={root:0.0}
    for n in root.preorder_iter():
        if n is not root: depth[n]=depth[n.parent_node]+(n.edge_length or 0)
    hgt={}
    for n in root.postorder_iter():
        hgt[n]=0 if n.is_leaf() else 1+max(hgt[c] for c in n.child_node_iter())
    Hm=hgt[root]; rr=lambda n: R0*(1-hgt[n]/Hm)
    ang={}
    def setang(n):
        if n.is_leaf(): ang[n]=th[n]; return
        for c in n.child_node_iter(): setang(c)
        a=[ang[c] for c in n.child_node_iter()]; ang[n]=(min(a)+max(a))/2
    setang(root)
    xy=lambda r,t:(r*np.cos(t),r*np.sin(t))
    segs=[];cols=[];dots95=[];dots80=[]
    ccache={}
    def colour(n):
        cs={cls(l) for l in labs(n)}; return LCOL(next(iter(cs))) if len(cs)==1 else "#222222"
    for n in root.preorder_iter():
        if n.is_leaf(): continue
        ch=list(n.child_node_iter()); a=sorted(ang[c] for c in ch); r=rr(n)
        t=np.linspace(a[0],a[-1],max(2,int((a[-1]-a[0])/0.01)+2))
        segs.append(np.c_[r*np.cos(t),r*np.sin(t)]); cols.append(colour(n))
        for c in ch:
            segs.append(np.array([xy(r,ang[c]),xy(rr(c),ang[c])])); cols.append(colour(c))
            if not c.is_leaf():
                _,b=sup(c)
                if b is not None:
                    (dots95 if b>=95 else dots80 if b>=80 else []).append(xy(rr(c),ang[c]))
    ax.add_collection(LineCollection(segs,colors=cols,linewidths=0.35,capstyle="round"))
    if dots80: ax.scatter(*np.array(dots80).T,s=sizes[1],c="#9E9E9E",edgecolors="none",zorder=3,linewidths=0)
    if dots95: ax.scatter(*np.array(dots95).T,s=sizes[0],c="black",edgecolors="none",zorder=4,linewidths=0)
    # guias pontilhadas ate o anel + aneis
    guide=[np.array([xy(rr(l),th[l]),xy(R0*1.03,th[l])]) for l in leaves if rr(l)<R0*1.02]
    ax.add_collection(LineCollection(guide,colors="#C8C8C8",linewidths=0.2,linestyles=(0,(1,1.5))))
    dth=np.rad2deg(span/(N-1))/2
    r1=R0*1.03; r2=r1+ringw; r3=r2+0.006; r4=r3+ringw
    for l in leaves:
        t=np.rad2deg(th[l]); L=l.taxon.label; c=cls(L); g=grp[sp(L)]
        ax.add_patch(Wedge((0,0),r2,t-dth,t+dth,width=ringw,fc=LCOL(c),ec="none",lw=0))
        ax.add_patch(Wedge((0,0),r4,t-dth,t+dth,width=ringw,fc=GC[g],ec="none",lw=0))
    if tiplab:
        for l in leaves:
            t=th[l]; d=np.rad2deg(t)%360; flip=90<d<270
            x,y=xy(r4+0.012,t); txt=tiplab(l.taxon.label)
            if txt: ax.text(x,y,txt,rotation=d-180 if flip else d,rotation_mode="anchor",ha="right" if flip else "left",va="center",fontsize=labsize)
    # rotulos de linhagem (fora)
    def lab_arc(name,leafset,col,rad,off=0.0):
        a=[th[l] for l in leaves if l.taxon.label in leafset]; t=(min(a)+max(a))/2+off
        x,y=xy(rad,t); d=np.rad2deg(t)%360
        ax.text(x,y,name,ha="center",va="center",fontsize=7.5,fontweight="bold",color=col)
    return dict(leaves=leaves,th=th,r4=r4,xy=xy,N=N,ang=ang,rr=rr,lab_arc=lab_arc)

# ---------- Figura 1: arvore circular completa + lista de especies elegiveis
W=180*MM; fig=plt.figure(figsize=(W,172*MM))
ax=fig.add_axes([0.014,0.13,0.646,0.86]); ax.set_aspect("equal"); ax.axis("off")
info=circ(ax,ref.seed_node,R0=1.0,tiplab=None)
lim=1.5; ax.set_xlim(-lim,lim); ax.set_ylim(-lim,lim)
# rotulos de linhagem ao redor
for name,gset in (("NIK1/2",G["NIK1/2"]),("NIK5/6",G["NIK5/6"]),("NIK3",G["NIK3"]),("NIK4",G["NIK4"])):
    info["lab_arc"](name,gset,LCOL(name),1.36)
info["lab_arc"]("SERK",G["SERK"],LCOL("SERK"),1.40,off=-0.6)
nonseed=frozenset(l for l in allt if cls(l)=="Outras LRR-II")
info["lab_arc"]("Outras LRR-II",nonseed,"#2B8CC4",1.40)
# ancoras de Arabidopsis (rotulos com separacao minima)
anc=[]
for ln in info["leaves"]:
    l=ln.taxon.label
    if l.startswith("Arabidopsis_thaliana|") and (roles[l] in("ingroup","serk")):
        nm=l.split("|")[1].replace("_CIK"," / CIK").replace("_BAK1"," (BAK1)").replace("_BKK1"," (BKK1)")
        anc.append([info["th"][ln],"At"+nm,info["th"][ln]])
anc.sort(key=lambda a:a[0]); sep=0.045
for i in range(1,len(anc)):
    if anc[i][0]-anc[i-1][0]<sep: anc[i][0]=anc[i-1][0]+sep
for t,nm,t0 in anc:
    x,y=info["xy"](info["r4"]+0.012,t0); xe,ye=info["xy"](info["r4"]+0.06,t); xt,yt=info["xy"](info["r4"]+0.065,t)
    ax.plot([x,xe],[y,ye],color="black",lw=0.3)
    d=np.rad2deg(t)%360; flip=90<d<270
    ax.text(xt,yt,nm,fontsize=5.2,rotation=d-180 if flip else d,rotation_mode="anchor",ha="right" if flip else "left",va="center")
# escala
ax.plot([-1.3,-1.3+0.2/ (max(0.0001,1))*0 ],[ -1.33,-1.33],alpha=0)
# legendas (embaixo)
lax=fig.add_axes([0.0,0.0,0.66,0.13]); lax.axis("off"); lax.set_xlim(0,1); lax.set_ylim(0,1)
x=0.02; lax.text(x,0.93,"Anel interno: linhagem",fontsize=6.5,fontweight="bold",va="top")
for i,(k,c) in enumerate(LC.items()):
    xx=0.02+(i%3)*0.32; yy=0.68-(i//3)*0.22
    lax.add_patch(Rectangle((xx,yy-0.07),0.03,0.13,fc=c,ec="none")); lax.text(xx+0.04,yy,k,fontsize=6.2,va="center")
lax.text(0.02,0.18,"Suporte UFBoot2 nos nós:",fontsize=6.5,fontweight="bold",va="center")
lax.scatter([0.30],[0.18],s=4,c="black"); lax.text(0.315,0.18,"≥ 95",fontsize=6.2,va="center")
lax.scatter([0.40],[0.18],s=2.5,c="#9E9E9E"); lax.text(0.415,0.18,"80–94",fontsize=6.2,va="center")
lax.text(0.52,0.18,"(sem marcador: < 80)   Anel externo: grupo taxonômico",fontsize=6.2,va="center")
# lista de especies
sx=fig.add_axes([0.675,0.02,0.325,0.97]); sx.axis("off"); sx.set_xlim(0,1); sx.set_ylim(0,1)
sx.text(0.07,0.985,"Espécies elegíveis (BUSCO ≥ 70%)",fontsize=7.5,fontweight="bold",va="top")
sx.text(0.07,0.955,"BUSCO completo (%) à direita; n = sequências no clado",fontsize=5.4,va="top",color="#444")
y=0.925; dy=0.0212
spc=collections.Counter(sp(l) for l in allt)
for g in GORD:
    members=sorted([s for s in grp if grp[s]==g], key=lambda s:s)
    sx.add_patch(Rectangle((0,y-0.009),0.035,0.017,fc=GC[g],ec="none")); sx.text(0.05,y,GNAME[g],fontsize=6.2,fontweight="bold",va="center"); y-=dy*0.95
    for s in members:
        sx.text(0.06,y,italic(s),fontsize=5.7,style="italic",va="center",color="#111" if s in inclade else "#888")
        sx.text(0.74,y,f"{busco[s]:.1f}",fontsize=5.5,va="center",ha="right",color="#111" if s in inclade else "#888")
        sx.text(0.95,y,f"{spc[s]}" if s in inclade else "–",fontsize=5.5,va="center",ha="right",color="#111" if s in inclade else "#888"); y-=dy*0.86
    y-=dy*0.18
fig.text(0.002,0.985,"A",fontsize=11,fontweight="bold",va="top"); fig.text(0.672,0.995,"B",fontsize=11,fontweight="bold",va="top")
save(fig,"Figure1_circular_tree")

# ---------- Figura S1: clado NIK/CIK com especies nas pontas
sub=find_split(ref,ing); 
fig=plt.figure(figsize=(W,180*MM)); ax=fig.add_axes([0,0,1,1]); ax.set_aspect("equal"); ax.axis("off")
def tl(l): return abbr(sp(l))
inf=circ(ax,sub,R0=1.0,tiplab=tl,ringw=0.04,labsize=4.4,sizes=(1.8,1.1))
ax.set_xlim(-1.5,1.5); ax.set_ylim(-1.5,1.5)
for name in ("NIK1/2","NIK5/6","NIK3","NIK4"): inf["lab_arc"](name,G[name],LCOL(name),0.55 if False else 1.42)
ax.text(-1.48,1.46,"Clado NIK/CIK (215 sequências; 30 angiospermas)",fontsize=7.5,fontweight="bold",va="top")
ax.text(-1.48,1.395,"Anel interno: linhagem · anel externo: grupo taxonômico\nPontas: inicial do gênero + 3 letras do epíteto\nNós: ● UFBoot2 ≥ 95 (cinza: 80–94)",fontsize=6,va="top",linespacing=1.4)
hx=[Line2D([0],[0],marker="s",ls="",color=GC[g],label=GNAME[g],markersize=4) for g in GORD if g in {grp[s] for s in inclade}]
leg1=ax.legend(handles=hx,loc="lower left",bbox_to_anchor=(0.008,0.01),fontsize=5.8,frameon=False,ncol=1,title="Grupo taxonômico",title_fontsize=6.2,handletextpad=0.3,labelspacing=0.25)
ax.add_artist(leg1)
hl=[Line2D([0],[0],marker="s",ls="",color=LC[k],label=k,markersize=4) for k in ("NIK1/2","NIK5/6","NIK3","NIK4")]
ax.legend(handles=hl,loc="lower right",bbox_to_anchor=(0.992,0.01),fontsize=5.8,frameon=False,title="Linhagem",title_fontsize=6.2,handletextpad=0.3,labelspacing=0.25)
fig.add_artist(ax.legend_) if False else None
save(fig,"FigureS1_circular_NIK_clade_species")
print("fig1/S1 ok")

# ---------- Figura 2: arvore colapsada (comprimentos de ramo reais)
collapse=lambda n:(not n.is_leaf()) and len({cls(l) for l in labs(n)})==1
depth={}
for n in ref.preorder_node_iter(): depth[n]=(depth[n.parent_node] if n.parent_node else 0)+(n.edge_length or 0)
ypos={}; cnt=[0]
def layout(n):
    if n.is_leaf() or collapse(n): ypos[n]=cnt[0]; cnt[0]+=1.3; return
    for c in sorted(n.child_node_iter(), key=lambda c:-len(labs(c))): layout(c)
    ypos[n]=np.mean([ypos[c] for c in n.child_node_iter()])
layout(ref.seed_node)
fig,ax=plt.subplots(figsize=(180*MM,135*MM))
def draw(n):
    x0=depth[n]
    if n.is_leaf() or collapse(n):
        c=next(iter({cls(l) for l in labs(n)})); xm=max(depth[l] for l in n.leaf_iter()); h=0.3*min(1+np.log2(len(labs(n)))/2.2,3.2)
        ax.add_patch(Polygon([[x0,ypos[n]],[xm,ypos[n]-h/2],[xm,ypos[n]+h/2]],closed=True,fc=LCOL(c),ec="none",alpha=.92))
        main=c.startswith("NIK") or c=="SERK"
        ax.text(xm+0.012,ypos[n],f"{c if main else 'Outras LRR-II'}  (n = {len(labs(n))}; {len({sp(l) for l in labs(n)})} esp.)",va="center",fontsize=7.5 if main else 6.3,fontweight="bold" if c.startswith("NIK") else "normal"); return
    ys=[]
    for ch in n.child_node_iter():
        ax.plot([depth[n],depth[ch]],[ypos[ch],ypos[ch]],color="k",lw=.7); draw(ch); ys.append(ypos[ch])
    ax.plot([depth[n],depth[n]],[min(ys),max(ys)],color="k",lw=.7)
    for ch in n.child_node_iter():
        a,b=sup(ch)
        if b is not None and not ch.is_leaf() and len(labs(ch))>=5:
            ax.text(depth[ch]-0.006,ypos[ch]-0.1,f"{a:.0f}/{b:.0f}",fontsize=5.8,ha="right",va="bottom",color="#B03A2E" if b<80 else "k")
draw(ref.seed_node)
ax.set_ylim(cnt[0]+0.2,-1.0); ax.set_xlim(-0.22,max(depth.values())+0.95); ax.axis("off")
ax.plot([0,0.2],[cnt[0]-0.1]*2,"k",lw=1); ax.text(0.1,cnt[0]+0.2,"0,2 substituições/sítio",ha="center",fontsize=6.5)
fig.subplots_adjust(left=0.01,right=0.99,top=0.99,bottom=0.02); save(fig,"Figure2_collapsed_tree")

# ---------- Figura 3: copias por especie (duas colunas)
lin=["NIK1/2","NIK5/6","NIK3","NIK4","SERK"]
c2=collections.defaultdict(collections.Counter)
for l in allt: c2[sp(l)][cls(l)]+=1
sl=sorted(grp,key=lambda s:(GORD.index(grp[s]),s)); half=18
fig,axs=plt.subplots(1,2,figsize=(180*MM,126*MM))
cm=plt.get_cmap("YlOrBr")
for k,(ax,sub) in enumerate(zip(axs,(sl[:half],sl[half:]))):
    Mx=np.array([[c2[s][x] for x in lin] for s in sub],float)
    im=ax.imshow(np.minimum(Mx,10),cmap=cm,vmin=0,vmax=10,aspect="auto")
    for i in range(Mx.shape[0]):
        for j in range(5): ax.text(j,i,int(Mx[i,j]),ha="center",va="center",fontsize=6.5,color="white" if Mx[i,j]>=7 else "k")
    ax.set_xticks(range(5)); ax.set_xticklabels(lin,rotation=45,ha="left",fontsize=7); ax.xaxis.tick_top()
    ax.set_yticks(range(len(sub))); ax.set_yticklabels([italic(s) for s in sub],fontstyle="italic",fontsize=6.8)
    for i,s in enumerate(sub): ax.add_patch(Rectangle((-0.5-0.22,i-0.5),0.18,1,fc=GC[grp[s]],ec="none",clip_on=False,transform=ax.transData))
    for i in range(1,len(sub)):
        if grp[sub[i]]!=grp[sub[i-1]]: ax.axhline(i-.5,color="k",lw=.5)
    for sp_ in ax.spines.values(): sp_.set_visible(False)
    ax.tick_params(length=0); ax.tick_params(axis='y',pad=11)
    ax.text(-0.12,1.13,"AB"[k],transform=ax.transAxes,fontsize=11,fontweight="bold")
fig.subplots_adjust(left=0.205,right=0.985,top=0.87,bottom=0.25,wspace=0.66)
cax=fig.add_axes([0.35,0.155,0.3,0.015]); cb=fig.colorbar(im,cax=cax,orientation="horizontal"); cb.set_label("Número de cópias (≥ 10 saturado)",fontsize=7); cb.ax.tick_params(labelsize=6.5)
hx=[Line2D([0],[0],marker="s",ls="",color=GC[g],label=GNAME[g],markersize=4.5) for g in GORD]
fig.legend(handles=hx,loc="lower center",bbox_to_anchor=(0.5,0.012),ncol=5,fontsize=6,frameon=False,handletextpad=0.2,columnspacing=0.8)
save(fig,"Figure3_copies_per_species")

# ---------- Figura 4: robustez entre matrizes
TR={m:load(m) for m in MATS}
keys=["NIK (clado)","SERK*","NIK3+NIK4","NIK1/2+NIK5/6","NIK3","NIK4","NIK1/2","NIK5/6"]
KN=["Clado NIK/CIK","SERK*","NIK3+NIK4","NIK1/2+NIK5/6","NIK3","NIK4","NIK1/2","NIK5/6"]
A=np.full((len(MATS),len(keys)),np.nan); P=np.zeros(A.shape,bool)
for i,m in enumerate(MATS):
    for j,k in enumerate(keys):
        n=find_split(TR[m],G[k])
        if n is not None: P[i,j]=True; A[i,j]=sup(n)[1] if sup(n)[1] is not None else np.nan
shared=frozenset.intersection(*[frozenset(x.taxon.label for x in t.leaf_node_iter()) for t in TR.values()])
tns=dendropy.TaxonNamespace(sorted(shared)); Cc={}
for m,t in TR.items():
    c=t.clone(1); c.retain_taxa_with_labels(shared); c.migrate_taxon_namespace(tns); c.is_rooted=False; c.encode_bipartitions(); Cc[m]=c
nrf=np.array([[treecompare.symmetric_difference(Cc[a],Cc[b])/(2*(len(shared)-3)) for b in MATS] for a in MATS])
fig,axs=plt.subplots(1,2,figsize=(180*MM,88*MM),gridspec_kw={"width_ratios":[1.08,1]})
ax=axs[0]; cm=plt.get_cmap("Blues").copy(); cm.set_bad("white")
ax.imshow(np.where(P,A,np.nan),cmap=cm,vmin=40,vmax=100,aspect="auto")
for i in range(len(MATS)):
    for j in range(len(keys)):
        if not P[i,j]: ax.text(j,i,"×",ha="center",va="center",fontsize=8,color="#B03A2E")
        elif not np.isnan(A[i,j]): ax.text(j,i,f"{A[i,j]:.0f}",ha="center",va="center",fontsize=6.3,color="white" if A[i,j]>=75 else "k")
ax.set_xticks(range(len(keys))); ax.set_xticklabels(KN,rotation=45,ha="right",fontsize=6.8); ax.set_yticks(range(len(MATS))); ax.set_yticklabels([str(i+1) for i in range(len(MATS))],fontsize=7)
ax.set_ylabel("Matriz (Tabela 1)",fontsize=7.5)
for y in (4.5,6.5): ax.axhline(y,color="k",lw=.6)
fig.text(0.012,0.965,"A",fontsize=11,fontweight="bold",va="top")
ax=axs[1]; im=ax.imshow(nrf*100,cmap="viridis_r",vmin=0,vmax=55)
for i in range(len(MATS)):
    for j in range(len(MATS)): ax.text(j,i,f"{nrf[i,j]*100:.0f}",ha="center",va="center",fontsize=5.6,color="w" if nrf[i,j]<.3 else "k")
ax.set_xticks(range(len(MATS))); ax.set_xticklabels([str(i+1) for i in range(len(MATS))],fontsize=6.8); ax.set_yticks(range(len(MATS))); ax.set_yticklabels([str(i+1) for i in range(len(MATS))],fontsize=6.8)
ax.set_xlabel("Matriz (Tabela 1)",fontsize=7.5)
cb=fig.colorbar(im,ax=ax,fraction=.046,pad=.03); cb.set_label("RF normalizado (%)",fontsize=7); cb.ax.tick_params(labelsize=6.5)
fig.text(0.56,0.965,"B",fontsize=11,fontweight="bold",va="top")
fig.subplots_adjust(left=0.10,right=0.97,top=0.93,bottom=0.27,wspace=0.40); save(fig,"Figure4_robustness")

# ---------- Figura 5: comparacao 85 x 70
R85=pathlib.Path("res85/results_full")
def load85(m): return dendropy.Tree.get(path=str(R85/f"05_trees/{m}/{m}.treefile"),schema="newick",preserve_underscores=True,rooting="force-rooted")
AT=lambda n:f"Arabidopsis_thaliana|{n}"
NN={k:AT(v) for k,v in dict(N1="NIK1_CIK5",N2="NIK2_CIK6",N3="NIK3_CIK1",N4="NIK4_CIK4",N5="NIK5_CIK2",N6="NIK6_CIK3").items()}
SK=[AT(x) for x in("SERK1","SERK2","SERK3_BAK1","SERK4_BKK1","SERK5")]
GG={"Clado NIK/CIK":([NN[k] for k in NN],SK),"NIK3 + NIK4":([NN["N3"],NN["N4"]],[NN[k] for k in("N1","N2","N5","N6")]+SK),"NIK1/2 + NIK5/6":([NN[k] for k in("N1","N2","N5","N6")],[NN["N3"],NN["N4"]]+SK)}
def supp(t,ing_,forb):
    n=mrca(t,ing_); 
    if n is None or (labs(n)&set(forb)): return np.nan
    return sup(n)[1] if sup(n)[1] is not None else np.nan
T85={m:load85(m) for m in MATS}; T70=TR
U={g:{r:[supp((T85 if r=="85" else T70)[m],*GG[g]) for m in MATS] for r in("85","70")} for g in GG}
nr=[]
for m in MATS:
    a,b=T85[m].clone(1),T70[m].clone(1); sh={l.taxon.label for l in a.leaf_node_iter()}&{l.taxon.label for l in b.leaf_node_iter()}
    ns=dendropy.TaxonNamespace(sorted(sh))
    for t in(a,b): t.retain_taxa_with_labels(sh);t.migrate_taxon_namespace(ns);t.is_rooted=False;t.encode_bipartitions()
    nr.append(treecompare.symmetric_difference(a,b)/(2*(len(sh)-3)))
def summ(p):
    d=dict(l.split("\t") for l in open(p/"03_clade/clade_summary.txt").read().splitlines()[:6] if "\t" in l); return [int(d["n_ingroup"]),int(d["n_serk"]),int(d["n_other_lrrii"])]
CC={"85":summ(R85),"70":summ(B)}
col={"85":"#8FA3B8","70":"#D55E00"}; x=np.arange(11); w=0.38
fig=plt.figure(figsize=(180*MM,112*MM)); gs=fig.add_gridspec(2,3,hspace=0.55,wspace=0.32,height_ratios=[1,1],left=0.075,right=0.99,top=0.86,bottom=0.1)
for i,g in enumerate(GG):
    ax=fig.add_subplot(gs[0,i])
    for j,r in enumerate(("85","70")): ax.bar(x+(j-.5)*w,np.nan_to_num(U[g][r]),w,color=col[r],label=f"BUSCO ≥ {r}%",lw=0)
    ax.axhline(95,ls=":",c="k",lw=.6); ax.set_ylim(0,105); ax.set_xticks(x); ax.set_xticklabels([str(k+1) for k in x],fontsize=6.5); ax.set_xlabel("Matriz (Tabela 1)",fontsize=7)
    if i==0: ax.set_ylabel("UFBoot2",fontsize=7.5)
    ax.set_title(g,fontsize=7.5,fontweight="bold",loc="left"); ax.spines[["top","right"]].set_visible(False)
    ax.text(-0.18 if i==0 else -0.14,1.2,"ABC"[i],transform=ax.transAxes,fontsize=11,fontweight="bold")
    if i==2: hh,ll=ax.get_legend_handles_labels()
fig.legend(hh,ll,loc="upper right",bbox_to_anchor=(0.99,1.0),ncol=2,fontsize=6.8,frameon=False,handlelength=1.2)
ax=fig.add_subplot(gs[1,:2]); ax.bar(x,nr,color="#555555",lw=0); ax.set_xticks(x); ax.set_xticklabels([str(k+1) for k in x],fontsize=6.5); ax.set_xlabel("Matriz (Tabela 1)",fontsize=7); ax.set_ylabel("RF normalizado (85 × 70)",fontsize=7.5)
ax.spines[["top","right"]].set_visible(False); ax.text(-0.075,1.1,"D",transform=ax.transAxes,fontsize=11,fontweight="bold")
ax=fig.add_subplot(gs[1,2]); xx=np.arange(3); lab=["NIK/CIK","SERK","Outras\nLRR-II"]
for j,r in enumerate(("85","70")):
    ax.bar(xx+(j-.5)*w,CC[r],w,color=col[r],lw=0)
    for k,v in enumerate(CC[r]): ax.text(k+(j-.5)*w,v+4,str(v),ha="center",fontsize=6.3)
ax.set_xticks(xx); ax.set_xticklabels(lab,fontsize=6.8); ax.set_ylabel("Sequências no clado",fontsize=7.5); ax.set_ylim(0,250); ax.spines[["top","right"]].set_visible(False)
ax.text(-0.3,1.1,"E",transform=ax.transAxes,fontsize=11,fontweight="bold")
save(fig,"Figure5_comparison_85_vs_70"); print("all ok")
