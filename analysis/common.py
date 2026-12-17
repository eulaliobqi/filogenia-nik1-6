import csv, dendropy, pathlib, collections, warnings
warnings.filterwarnings("ignore")
B = pathlib.Path("res85/results_full")
MATS = ["full_near_trim","full_near_muscle_trim","full_far_trim","full_far_muscle_trim","full_far_raw",
        "ecd_near_trim","ecd_near_muscle_trim","kin_near_trim","kin_near_muscle_trim","kin_far_trim","kin_far_muscle_trim"]
roles = {r["leaf"]: r["role"] for r in csv.DictReader(open(B/"04_final_set/roles.tsv"), delimiter="\t")}
def load(m, ext="treefile"):
    return dendropy.Tree.get(path=str(B/f"05_trees/{m}/{m}.{ext}"), schema="newick",
                             preserve_underscores=True, rooting="force-rooted")
def sup(label):
    """(shalrt, ufboot) from 'a/b' internal label"""
    try:
        a, b = label.split("/"); return float(a), float(b)
    except Exception:
        return None, None
def labels(node): return frozenset(l.taxon.label for l in node.leaf_iter())
def find_split(tree, group):
    """edge (node) whose descendant leaf set == group (rooted tree), or complement; returns node or None"""
    g = frozenset(group); allt = frozenset(l.taxon.label for l in tree.leaf_node_iter())
    g = g & allt
    for n in tree.postorder_node_iter():
        if n.is_leaf(): continue
        s = labels(n)
        if s == g or (allt - s) == g: return n
    return None
def sp(l): return l.split("|")[0]

import sys
sys.path.insert(0, "bin")
from support_reroot import reroot_keep_support
def serk_split(tree):
    serk = {l for l, r in roles.items() if r == "serk"}
    allt = frozenset(l.taxon.label for l in tree.leaf_node_iter())
    serk &= allt
    best = None
    for n in tree.postorder_node_iter():
        if n.is_leaf() or n is tree.seed_node: continue
        s = labels(n)
        for side in (s, allt - s):
            k = len(side & serk)
            if k >= 0.95*len(serk) and len(side) <= len(serk)+3:
                if best is None or len(side) < len(best[0]): best = (side, n)
    return best
def rooted(m):
    t = load(m); b = serk_split(t)
    if b is None: return t, None
    side, n = b
    if labels(n) != side:   # side is complement: root on this edge anyway
        pass
    reroot_keep_support(t, n.edge)
    # make the serk side a child of root
    return t, side
QUERY = ["NIK1_CIK5","NIK2_CIK6","NIK3_CIK1","NIK4_CIK4","NIK5_CIK2","NIK6_CIK3"]
def qleaf(q): return f"Arabidopsis_thaliana|{q}"
