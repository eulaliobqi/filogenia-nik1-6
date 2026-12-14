#!/usr/bin/env python3
"""Reduz um proteoma ao transcrito primario (isoforma mais longa por gene) e padroniza cabecalhos
como  >Genero_especie|ID.  --regex 'none' = proteoma ja e primario (mantem tudo).
--regex = expressao com UM grupo de captura que extrai o ID do GENE a partir do CABECALHO COMPLETO
(ex. Ensembl: 'gene:(\\S+)')."""
import argparse, re, sys

def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if name is not None: yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            elif line.strip():
                buf.append(line.strip())
    if name is not None: yield name, "".join(buf)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", required=True); ap.add_argument("--regex", required=True)
    ap.add_argument("--in", dest="inp", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--stats", required=True); ap.add_argument("--min-len", type=int, default=100)
    ap.add_argument("--feature-table", default="", help="NCBI *_feature_table.txt: mapeia product_accession -> GeneID")
    a = ap.parse_args()
    ftmap = {}
    if a.feature_table:
        for line in open(a.feature_table):
            if line.startswith("#"): continue
            c = line.rstrip("\n").split("\t")
            if len(c) > 16 and c[0] == "CDS" and c[10]: ftmap[c[10]] = c[15] or c[16]
        if not ftmap: sys.exit("ERRO: feature table sem linhas CDS")
    rx = None if (a.regex.lower() == "none" or a.feature_table) else re.compile(a.regex)
    if rx is not None and rx.groups != 1:
        sys.exit("ERRO: --regex precisa ter exatamente 1 grupo de captura")
    best, n_in, n_short, seen, n_unmapped = {}, 0, 0, set(), 0
    for hdr, seq in read_fasta(a.inp):
        n_in += 1
        pid = hdr.split()[0]
        seq = seq.replace("*", "").upper()
        if len(seq) < a.min_len: n_short += 1; continue
        if pid in seen: sys.exit(f"ERRO: ID de proteina duplicado: {pid}")
        seen.add(pid)
        if a.feature_table:
            if pid not in ftmap: n_unmapped += 1; gene = pid
            else: gene = ftmap[pid]
        elif rx is None: gene = pid
        else:
            m = rx.search(hdr)
            if not m: sys.exit(f"ERRO: regex nao casou com o cabecalho de {pid} (species={a.species})")
            gene = m.group(1)
        if gene not in best or len(seq) > len(best[gene][1]): best[gene] = (pid, seq)
    if a.feature_table and n_unmapped > 0.02 * max(n_in, 1):
        sys.exit(f"ERRO: {n_unmapped}/{n_in} proteinas sem GeneID na feature table (>2%)")
    with open(a.out, "w") as o:
        for gene, (pid, seq) in sorted(best.items()):
            safe = re.sub(r"[^A-Za-z0-9._-]", "_", pid)
            o.write(f">{a.species}|{safe}\n{seq}\n")
    with open(a.stats, "w") as o:
        o.write("species\tn_in\tn_short_dropped\tn_genes_out\n")
        o.write(f"{a.species}\t{n_in}\t{n_short}\t{len(best)}\n")
    if not best: sys.exit("ERRO: proteoma vazio apos filtros")

if __name__ == "__main__":
    main()
