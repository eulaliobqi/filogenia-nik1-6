#!/usr/bin/env python3
"""Baixa as sequencias-query (Arabidopsis) do UniProt REST e grava FASTA + tabela de dominios.
Cada query e identificada pelo locus AGI/UniProt; o script ABORTA se o gene retornado
nao bater com o esperado (nada de aceitar o primeiro hit)."""
import json, sys, urllib.request, urllib.parse

# (rotulo_no_pipeline, papel, chave) -- chave: 'acc:XXXX' ou 'locus:AtNgNNNNN'
QUERIES = [
    ("NIK3_CIK1", "ingroup",  "acc:Q93ZS4"),
    ("NIK5_CIK2", "ingroup",  "acc:Q0WVM4"),
    ("NIK6_CIK3", "ingroup",  "acc:Q8VYT3"),
    ("NIK4_CIK4", "ingroup",  "acc:C0LGU5"),
    ("NIK1_CIK5", "ingroup",  "acc:Q9LFS4"),
    ("NIK2_CIK6", "ingroup",  "acc:Q8RY65"),
    ("SERK1", "outgroup_serk", "locus:At1g71830"),
    ("SERK2", "outgroup_serk", "locus:At1g34210"),
    ("SERK3_BAK1", "outgroup_serk", "locus:At4g33430"),
    ("SERK4_BKK1", "outgroup_serk", "locus:At2g13790"),
    ("SERK5", "outgroup_serk", "locus:At2g13800"),
    ("BRI1",  "outgroup_far", "locus:At4g39400"),
    ("FLS2",  "outgroup_far", "locus:At5g46330"),
    ("HAESA", "outgroup_far", "locus:At4g28490"),
    ("ERECTA","outgroup_far", "locus:At2g26330"),
    ("CLV1",  "outgroup_far", "locus:At1g75820"),
]
FIELDS = "accession,gene_names,organism_id,reviewed,sequence,ft_domain,ft_transmem,ft_signal,length"

def get(url):
    with urllib.request.urlopen(url, timeout=60) as r:
        return json.load(r)

def fetch(key):
    kind, val = key.split(":", 1)
    if kind == "acc":
        d = get(f"https://rest.uniprot.org/uniprotkb/{val}.json")
        return d
    q = f"(gene:{val}) AND (organism_id:3702) AND (reviewed:true)"
    url = "https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode(
        {"query": q, "format": "json", "size": 5})
    res = get(url)["results"]
    if len(res) != 1:
        sys.exit(f"ERRO: {key} retornou {len(res)} entradas (esperado 1): "
                 f"{[r['primaryAccession'] for r in res]}")
    return res[0]

def main(outdir):
    fa, tsv, meta = [], ["label\trole\taccession\tgene_names\tlength\tsp_end\ttm_start\ttm_end\tkin_start\tkin_end"], {}
    for label, role, key in QUERIES:
        d = fetch(key)
        acc = d["primaryAccession"]
        assert d["organism"]["taxonId"] == 3702, (label, "organismo errado")
        assert d["entryType"].startswith("UniProtKB reviewed"), (label, "nao-revisado")
        names = [g.get("geneName", {}).get("value", "") for g in d.get("genes", [])]
        loci = [o["value"] for g in d.get("genes", []) for o in g.get("orderedLocusNames", [])]
        if key.startswith("locus:"):
            assert key.split(":")[1].lower() in [l.lower() for l in loci], (label, "locus nao confere", loci)
        seq = d["sequence"]["value"]
        assert len(seq) == d["sequence"]["length"]
        sp_end = tm_s = tm_e = kin_s = kin_e = ""
        for f in d.get("features", []):
            t, loc = f["type"], f["location"]
            s, e = loc["start"]["value"], loc["end"]["value"]
            if t == "Signal": sp_end = e
            elif t == "Transmembrane" and tm_s == "": tm_s, tm_e = s, e
            elif t == "Domain" and "kinase" in f.get("description", "").lower(): kin_s, kin_e = s, e
        tsv.append("\t".join(map(str, [label, role, acc, "|".join(names + loci), len(seq), sp_end, tm_s, tm_e, kin_s, kin_e])))
        fa.append(f">Arabidopsis_thaliana|{label}\n{seq}\n")
        print(f"ok {label:12s} {acc} {names} {loci} len={len(seq)} kin={kin_s}-{kin_e} tm={tm_s}-{tm_e}", file=sys.stderr)
    open(f"{outdir}/queries.faa", "w").write("".join(fa))
    open(f"{outdir}/queries_domains.tsv", "w").write("\n".join(tsv) + "\n")

if __name__ == "__main__":
    main(sys.argv[1])
