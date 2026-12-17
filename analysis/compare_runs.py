"""Fase E: compara PHYLO BUSCO 85% (res85) x 70% (res70). Rodar na raiz de filogenia/."""
import csv, dendropy, pathlib, warnings, itertools
from dendropy.calculate import treecompare
warnings.filterwarnings("ignore")
R = {"85": pathlib.Path("res85/results_full"), "70": pathlib.Path("res70/results_full")}
MATS = ["full_near_trim","full_near_muscle_trim","full_far_trim","full_far_muscle_trim","full_far_raw",
        "ecd_near_trim","ecd_near_muscle_trim","kin_near_trim","kin_near_muscle_trim","kin_far_trim","kin_far_muscle_trim"]
AT = lambda n: f"Arabidopsis_thaliana|{n}"
NIK = {k: AT(v) for k, v in dict(N1="NIK1_CIK5",N2="NIK2_CIK6",N3="NIK3_CIK1",N4="NIK4_CIK4",N5="NIK5_CIK2",N6="NIK6_CIK3").items()}
SERK = [AT(x) for x in ("SERK1","SERK2","SERK3_BAK1","SERK4_BKK1","SERK5")]
def tsv(p): return list(csv.DictReader(open(p), delimiter="\t"))
def tree(run, m):
    return dendropy.Tree.get(path=str(R[run]/f"05_trees/{m}/{m}.treefile"), schema="newick",
                             preserve_underscores=True, rooting="force-rooted")
def sup(n):
    try: return float(n.label.split("/")[1])
    except Exception: return None
def mrca_info(t, leaves, forbid):
    L = {l.taxon.label: l for l in t.leaf_node_iter()}
    if not all(x in L for x in leaves): return "ausente", None, None
    n = t.mrca(taxon_labels=leaves)
    s = {l.taxon.label for l in n.leaf_iter()}
    return ("monofilético" if not (s & set(forbid)) else "NÃO monofilético"), sup(n), len(s)
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# 1. espécies e cópias
sp = {}
for run in R:
    c = {r["species"]: r for r in tsv(R[run]/"03_clade/clade_species_counts.tsv")}
    sp[run] = c
    summ = dict(l.split("\t") if "\t" in l else l.split(None, 1) for l in open(R[run]/"03_clade/clade_summary.txt").read().splitlines()[:10] if l.strip())
    P(f"[{run}%] espécies={len(c)} n_clade={summ.get('n_clade')} ingroup={summ.get('n_ingroup')} serk={summ.get('n_serk')} "
      f"outros_lrrii={summ.get('n_other_lrrii')} sup_ingroup={summ.get('support_ingroup')} sup_serk={summ.get('support_serk')}")
new = sorted(set(sp["70"]) - set(sp["85"])); lost = sorted(set(sp["85"]) - set(sp["70"]))
P("\nEspécies só em 70%:", ", ".join(f"{s}(ing={sp['70'][s]['ingroup']})" for s in new) or "-")
P("Espécies só em 85%:", ", ".join(lost) or "-")
P("\nCópias ingroup diferentes (85 -> 70):")
for s in sorted(set(sp["85"]) & set(sp["70"])):
    a, b = sp["85"][s]["ingroup"], sp["70"][s]["ingroup"]
    if a != b: P(f"  {s}: {a} -> {b}")

# 2. matriz de ortólogos
M = {run: {r["species"]: r for r in tsv(R[run]/"07_orthologs/iqtree_matrix.tsv")} for run in R}
cols = ["NIK1_CIK5","NIK2_CIK6","NIK3_CIK1","NIK4_CIK4","NIK5_CIK2","NIK6_CIK3"]
common = sorted(set(M["85"]) & set(M["70"]))
same = diff = 0; diffs = []
for s in common:
    for c in cols:
        a = set(M["85"][s][c].split(";")) - {"-"}; b = set(M["70"][s][c].split(";")) - {"-"}
        if a == b: same += 1
        else: diff += 1; diffs.append((s, c, ";".join(sorted(a)) or "-", ";".join(sorted(b)) or "-"))
P(f"\nMatriz de ortólogos ({len(common)} espécies comuns x 6 NIK): idêntico={same}, diferente={diff}")
for d in diffs: P("  ", *d)
P("\nOrtólogos nas espécies novas (70%):")
for s in new:
    if s in M["70"]: P(f"  {s}: " + " | ".join(f"{c.split('_')[0]}={M['70'][s][c]}" for c in cols))
for run in R:
    P(f"\n[{run}%] mudanças de papel vs árvore ampla: {len(tsv(R[run]/'07_orthologs/iqtree_role_changes.tsv'))}; "
      f"não atribuídos: {len(tsv(R[run]/'07_orthologs/iqtree_unassigned.tsv')) if (R[run]/'07_orthologs/iqtree_unassigned.tsv').exists() else 'n/d'}")

# 3. topologia por matriz
P("\nSuporte (UFBoot) por matriz  [85 | 70]")
groups = {"NIK (clado)": (list(NIK.values()), SERK),
          "NIK3+NIK4": ([NIK["N3"], NIK["N4"]], [NIK[k] for k in ("N1","N2","N5","N6")]+SERK),
          "NIK1/2+NIK5/6": ([NIK[k] for k in ("N1","N2","N5","N6")], [NIK["N3"], NIK["N4"]]+SERK)}
P("matriz".ljust(24), *[g.ljust(26) for g in groups], "RF_norm(85,70)")
for m in MATS:
    row = []; ts = {}
    for run in R:
        try: ts[run] = tree(run, m)
        except Exception: ts[run] = None
    for g, (ing, forb) in groups.items():
        cell = []
        for run in R:
            if ts[run] is None: cell.append("n/d"); continue
            st, u, n = mrca_info(ts[run], ing, forb)
            cell.append(("mono " if st == "monofilético" else "NAO ") + (f"{u:.0f}" if u is not None else "-"))
        row.append(" | ".join(cell).ljust(26))
    rf = "n/d"
    if all(ts.values()):
        shared = {l.taxon.label for l in ts["85"].leaf_node_iter()} & {l.taxon.label for l in ts["70"].leaf_node_iter()}
        a, b = ts["85"].clone(1), ts["70"].clone(1)
        tns = dendropy.TaxonNamespace(sorted(shared))
        for t in (a, b):
            t.retain_taxa_with_labels(shared); t.migrate_taxon_namespace(tns); t.is_rooted = False
            t.encode_bipartitions()
        d = treecompare.symmetric_difference(a, b); rf = f"{d/(2*(len(shared)-3)):.3f} ({len(shared)} folhas)"
    P(m.ljust(24), *row, rf)
open("figures_85/COMPARE_85_vs_70.txt", "w", encoding="utf-8").write("\n".join(out))
