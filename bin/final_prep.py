#!/usr/bin/env python3
"""Monta o conjunto final: membros do clado (curados) + grupos externos distantes (queries 'outgroup_far'),
aplica lista de exclusao e escreve members.faa, roles.tsv, og_far.txt, og_near.txt."""
import argparse, csv, sys
def read_fasta(path):
    d, name, buf = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name: d[name] = "".join(buf)
            name, buf = line[1:], []
        elif line: buf.append(line)
    if name: d[name] = "".join(buf)
    return d
ap = argparse.ArgumentParser()
ap.add_argument("--members", required=True); ap.add_argument("--report", required=True)
ap.add_argument("--queries", required=True); ap.add_argument("--queries-tsv", required=True)
ap.add_argument("--exclude", default=""); a = ap.parse_args()
mem = read_fasta(a.members); qs = read_fasta(a.queries)
role = {r["leaf"]: r["role"] for r in csv.DictReader(open(a.report), delimiter="\t")}
qrole = {"Arabidopsis_thaliana|" + r["label"]: r["role"] for r in csv.DictReader(open(a.queries_tsv), delimiter="\t")}
excl = set()
if a.exclude:
    excl = {l.strip() for l in open(a.exclude) if l.strip() and not l.startswith("#")}
    unknown = excl - set(mem)
    if unknown: sys.exit(f"ERRO: exclude contem IDs inexistentes: {sorted(unknown)[:5]}")
    protected = excl & set(qrole)
    if protected: sys.exit(f"ERRO: nao e permitido excluir queries: {sorted(protected)}")
if set(mem) - set(role): sys.exit("ERRO: members.faa tem IDs fora do relatorio")
final, roles = {}, {}
for k, s in mem.items():
    if k in excl: continue
    final[k] = s; roles[k] = role[k]
for k, r in qrole.items():
    if r == "outgroup_far": final[k] = qs[k]; roles[k] = "far"
for r in ("ingroup",):
    for k, v in qrole.items():
        if v == r and k not in final: sys.exit(f"ERRO: query {k} ausente do conjunto final")
with open("members.faa", "w") as o:
    for k, s in final.items(): o.write(f">{k}\n{s}\n")
with open("members_near.faa", "w") as o:   # sem grupos externos distantes (versao anti-LBA)
    for k, s_ in final.items():
        if roles[k] != "far": o.write(f">{k}\n{s_}\n")
with open("roles.tsv", "w") as o:
    o.write("leaf\tspecies\trole\n")
    for k, r in roles.items(): o.write(f"{k}\t{k.split('|')[0]}\t{r}\n")
with open("og_far.txt", "w") as o: o.write("".join(k + "\n" for k, r in roles.items() if r == "far"))
with open("og_near.txt", "w") as o: o.write("".join(k + "\n" for k, r in roles.items() if r == "serk"))
print(f"final: {len(final)} seqs; excluidas {len(excl)}", file=sys.stderr)
