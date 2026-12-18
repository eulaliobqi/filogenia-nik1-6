"""Auditoria: recalcula do zero (arvores + tabelas) cada numero citado em Metodos/Resultados. Rodar na raiz: python analysis/audit.py"""
import re
src=open("analysis/figs_frontiers.py",encoding="utf-8").read().split("# =============== arvore circular")[0]
exec(src)
import statistics
OK=[];BAD=[]
def chk(name,got,exp):
    (OK if got==exp else BAD).append((name,got,exp)); print(("OK  " if got==exp else "ERRO"),name,"| calculado:",got,"| texto:",exp)
# --- 2.1 proteomas
from collections import Counter
gc=Counter(grp.values()); print(gc)
chk("n proteomas",len(grp),36)
chk("carofitas",gc["charophyte"],2);chk("briofitas",gc["bryophyte"],2);chk("licofita",gc["lycophyte"],1);chk("samambaia",gc["fern"],1);chk("ANA",gc["ANA"],2)
chk("monocots",gc["monocot"],11);chk("eudicots",gc["basal_eudicot"]+gc["other_eudicot"]+gc["rosid"]+gc["asterid"],17)
chk("BUSCO min/max",(min(busco.values()),max(busco.values())),(71.3,100.0))
chk("excluidos 85%",sorted([s for s,v in busco.items() if v<85],key=lambda s:-busco[s]),["Oryza_sativa","Dioscorea_rotundata","Solanum_tuberosum","Asparagus_officinalis","Chara_braunii"])
# --- clado
cs=dict(l.split("\t") for l in open(B/"03_clade/clade_summary.txt").read().splitlines()[:11] if "\t" in l)
chk("n clado",int(cs["n_clade"]),367);chk("ingroup",int(cs["n_ingroup"]),215);chk("serk",int(cs["n_serk"]),130);chk("outras",int(cs["n_other_lrrii"]),22)
chk("especies no clado",len(inclade),34)
ing_sp={sp(l) for l in ing}; chk("especies NIK/CIK",len(ing_sp),30)
nonseed_sp={s for s in grp if grp[s] in("charophyte","bryophyte","lycophyte","fern")}
oth=[l for l in allt if roles[l] not in("ingroup","serk","outgroup_serk")]
print("roles",Counter(roles[l] for l in allt))
chk("outras LRR-II so sem sementes",{sp(l) for l in oth}<=nonseed_sp,True)
print("especies outras:",Counter(sp(l) for l in oth)); print("especies sem clado:",sorted(set(grp)-inclade))
# --- linhagens
for k,(n,s,a,b) in {"NIK1/2":(87,30,95.5,98),"NIK5/6":(40,29,100,100),"NIK3":(52,30,99.8,100),"NIK4":(36,30,100,100),"NIK3+NIK4":(88,30,86.3,78),"NIK1/2+NIK5/6":(127,30,99.8,100),"NIK (clado)":(215,30,99.4,100)}.items():
    S=G[k]; si=[l for l in S if l in ing]
    nd=find_split(ref,S); chk(f"{k} n,esp,suporte",(len(si),len({sp(l) for l in si}),sup(nd)),(n,s,(a,b)))
# --- duplicacoes: especies com genes distintos
def genes(s,col): return set(g for g in M[s][col].split(";") if g!="-")
ang=[s for s in M if s in ing_sp]
d34=[s for s in ang if not genes(s,"NIK3_CIK1")&genes(s,"NIK4_CIK4")]; chk("NIK3xNIK4 distintas",len(d34),30)
d12=[s for s in ang if genes(s,"NIK1_CIK5") and genes(s,"NIK2_CIK6") and not genes(s,"NIK1_CIK5")&genes(s,"NIK2_CIK6")]
print("NIK1xNIK2 distintas",len(d12),[ (s,grp[s]) for s in d12]); chk("NIK1xNIK2 n",len(d12),14)
print(Counter(grp[s] for s in d12))
d56=[s for s in ang if genes(s,"NIK5_CIK2") and genes(s,"NIK6_CIK3") and not genes(s,"NIK5_CIK2")&genes(s,"NIK6_CIK3")]; chk("NIK5xNIK6 distintas",sorted(d56),["Arabidopsis_thaliana","Brassica_rapa"])
co12=[s for s in ang if genes(s,"NIK1_CIK5")&genes(s,"NIK2_CIK6")]; print("NIK1/2 co-ortologas:",sorted((s,grp[s]) for s in co12))
print("NIK1 ausente:",[s for s in ang if not genes(s,"NIK1_CIK5")], "NIK5/6 ausente:",[s for s in ang if not genes(s,"NIK5_CIK2")])
# --- copias
c2=collections.defaultdict(Counter)
for l in allt: c2[sp(l)][cls(l)]+=1
print({s:dict(c2[s]) for s in("Musa_acuminata","Triticum_aestivum","Aquilegia_coerulea","Glycine_max","Oryza_sativa","Zea_mays")})
print("NIK-other:",[l for l in allt if cls(l)=="NIK-other"])
# --- SERK*: sequencias sem sementes dentro
sk=G["SERK*"]; print("SERK* n",len(sk),"nao-ingroup/serk dentro:",[l for l in sk if roles[l] not in("serk","outgroup_serk")])
# --- Fig.4/RF
TR={m:load(m) for m in MATS}
sh=frozenset.intersection(*[frozenset(x.taxon.label for x in t.leaf_node_iter()) for t in TR.values()]); chk("folhas comuns",len(sh),362)
tns=dendropy.TaxonNamespace(sorted(sh));Cc={}
for m,t in TR.items():
    c=t.clone(1);c.retain_taxa_with_labels(sh);c.migrate_taxon_namespace(tns);c.is_rooted=False;c.encode_bipartitions();Cc[m]=c
rf=lambda a,b: treecompare.symmetric_difference(Cc[a],Cc[b])/(2*(len(sh)-3))
full=MATS[:5];ecd=MATS[5:7];kin=MATS[7:]
r=lambda ps:(round(min(ps),2),round(max(ps),2))
import itertools
print("RF completas",r([rf(a,b) for a,b in itertools.combinations(full,2)]),"texto 0.01-0.11")
print("RF quinase",r([rf(a,b) for a,b in itertools.combinations(kin,2)]),"texto 0.16-0.20")
print("RF completas x quinase",r([rf(a,b) for a in full for b in kin]),"texto 0.29-0.39 (+ECD?)")
print("RF completas x ECD",r([rf(a,b) for a in full for b in ecd]),"RF ECD x kin",r([rf(a,b) for a in ecd for b in kin]),"ECD pair",rf(*ecd))
keys=["NIK (clado)","SERK*","NIK3+NIK4","NIK1/2+NIK5/6","NIK3","NIK4","NIK1/2","NIK5/6"]
tab={}
for m in MATS:
    tab[m]={k:(sup(find_split(TR[m],G[k]))[1] if find_split(TR[m],G[k]) is not None else None) for k in keys}
    print(m,tab[m])
def rng(ms,k): v=[tab[m][k] for m in ms if tab[m][k] is not None]; return (min(v),max(v))
print("clado todas:",rng(MATS,"NIK (clado)"),"texto 93-100")
for k in("NIK3","NIK4","NIK5/6","NIK1/2"): print(k,"completas",rng(full,k),"ECD",rng(ecd,k),"kin",rng(kin,k))
print("NIK3+NIK4 todas",rng(MATS,"NIK3+NIK4"),"ref",tab["full_near_trim"]["NIK3+NIK4"],"texto 78 ref; 64-88 demais")
print("NIK1/2 ECD+... ",[tab[m]["NIK1/2"] for m in MATS])
# clado sem SERK em todas?
print("clado tem SERK?",[m for m in MATS if (lambda n: n is None or bool(labs(n)&G['SERK']))(find_split(TR[m],ing))])

print("\n===== 85 x 70 =====")
R85=pathlib.Path("res85/results_full")
cs85=dict(l.split("\t") for l in open(R85/"03_clade/clade_summary.txt").read().splitlines()[:11] if "\t" in l); print(cs85)
roles85={r["leaf"]:r["role"] for r in csv.DictReader(open(R85/"04_final_set/roles.tsv"),delimiter="\t")}
print("roles85",Counter(roles85.values()))
sp85={sp(l) for l in roles85}; print("especies 85 no clado",len(sp85), "so em 70:",sorted(inclade-sp85))
print("Arabidopsis no clado 70:",sorted(l for l in allt if sp(l)=="Arabidopsis_thaliana"))
print("Arabidopsis no clado 85:",sorted(l for l in roles85 if sp(l)=="Arabidopsis_thaliana"))
M85={r["species"]:r for r in csv.DictReader(open(R85/"07_orthologs/iqtree_matrix.tsv"),delimiter="\t")}
cols=["NIK1_CIK5","NIK2_CIK6","NIK3_CIK1","NIK4_CIK4","NIK5_CIK2","NIK6_CIK3"]
com=[s for s in M85 if s in M and s in ing_sp]; print("especies comuns",len(com))
diff=[(s,c) for s in com for c in cols if set(M85[s][c].split(";"))!=set(M[s][c].split(";"))]
print("celulas comuns",len(com)*6,"diferentes",len(diff))
for s,c in diff: print("  ",s,c,"85:",M85[s][c],"| 70:",M[s][c], "| 70 contem 85:",set(M85[s][c].split(";"))<=set(M[s][c].split(";")))
# suporte 85
T85={m:dendropy.Tree.get(path=str(R85/f"05_trees/{m}/{m}.treefile"),schema="newick",preserve_underscores=True,rooting="force-rooted") for m in MATS}
for g,(a,b) in {"clado":(["NIK1_CIK5","NIK2_CIK6","NIK3_CIK1","NIK4_CIK4","NIK5_CIK2","NIK6_CIK3"],None),}.items(): pass
AT=lambda n:"Arabidopsis_thaliana|"+n
N={k:AT(k) for k in cols}
def u(t,ingl,forb):
    n=mrca(t,ingl); 
    if n is None or (labs(n)&set(forb)): return None
    return sup(n)[1]
serkA=[AT(x) for x in("SERK1","SERK2","SERK3_BAK1","SERK4_BKK1","SERK5")]
GG={"clado":(list(N.values()),serkA),"NIK3+4":([N["NIK3_CIK1"],N["NIK4_CIK4"]],[N[k] for k in("NIK1_CIK5","NIK2_CIK6","NIK5_CIK2","NIK6_CIK3")]+serkA),"NIK1/2+5/6":([N[k] for k in("NIK1_CIK5","NIK2_CIK6","NIK5_CIK2","NIK6_CIK3")],[N["NIK3_CIK1"],N["NIK4_CIK4"]]+serkA)}
for g,(i,f) in GG.items():
    print(g,"85:",[u(T85[m],i,f) for m in MATS]); print(g,"70:",[u(TR[m],i,f) for m in MATS])
nr=[]
for m in MATS:
    a,b=T85[m].clone(1),TR[m].clone(1); s_={l.taxon.label for l in a.leaf_node_iter()}&{l.taxon.label for l in b.leaf_node_iter()}
    ns=dendropy.TaxonNamespace(sorted(s_))
    for t in(a,b): t.retain_taxa_with_labels(s_);t.migrate_taxon_namespace(ns);t.is_rooted=False;t.encode_bipartitions()
    nr.append(round(treecompare.symmetric_difference(a,b)/(2*(len(s_)-3)),2))
print("RF 85x70",nr,"completas",r(nr[:5]),"parciais",r(nr[5:]))
