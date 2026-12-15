"""Reenraiza uma arvore dendropy preservando o suporte de cada BIPARTICAO.
O DendroPy guarda o rotulo de suporte no NO; ao reenraizar, os nos do caminho invertem de
sentido e o rotulo fica na aresta errada. Aqui o suporte e indexado pela bipartição (conjunto de
folhas, canonicizado pelo lado que NAO contem a folha de referencia) e reatribuido depois."""


def _leafsets(tree):
    leaves = {n: frozenset([n.taxon.label]) for n in tree.leaf_node_iter()}
    for n in tree.postorder_node_iter():
        if n not in leaves:
            leaves[n] = frozenset().union(*(leaves[c] for c in n.child_node_iter()))
    return leaves


def reroot_keep_support(tree, edge):
    allset = frozenset(n.taxon.label for n in tree.leaf_node_iter())
    ref = min(allset)

    def canon(s):
        return s if ref not in s else allset - s

    before = _leafsets(tree)
    sup = {canon(before[n]): n.label for n in tree.postorder_node_iter()
           if n.parent_node is not None and not n.is_leaf() and n.label is not None}
    tree.reroot_at_edge(edge, update_bipartitions=True)
    after = _leafsets(tree)
    for n in tree.postorder_node_iter():
        if n.is_leaf():
            continue
        n.label = None if n.parent_node is None else sup.get(canon(after[n]))
