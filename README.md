# nik-phylo — ortólogos de NIK1–NIK6 (clado NIK/CIK da LRR-RLK II)

**Nomenclatura:** NIK1–3 = nomes do UniProt (CIK5, CIK6, CIK1). **NIK4–6 (= CIK4, CIK2, CIK3) são nomes do autor**, não do UniProt (CIK2 = CLERK, CIK3 = SARK). Declarar isso nos Métodos.

Escopo: clado NIK/CIK; grupo externo interno = SERKs (e demais LRRII); grupo externo distante = BRI1, FLS2, HAESA, ERECTA, CLV1.

## Etapas
1. `--stage clade`: proteomas → (BUSCO) → candidatos (DIAMOND ∪ HMMER) → árvore ampla (MAFFT + ClipKIT + FastTree) → clado LRRII extraído e **relatório de curadoria** (`results/03_clade/`). Nada é descartado sozinho: ramos longos só são sinalizados.
2. Curar: ler `clade_summary.txt`, `clade_report.tsv`, `clade_species_counts.tsv`; opcional `--exclude ids.txt`.
3. `--stage phylo`: conjunto final → MAFFT L-INS-i (+ MUSCLE5) → ECD / quinase / completo → ClipKIT → IQ-TREE 2 (ModelFinder, UFBoot2 1000 + SH-aLRT 1000) em 2 conjuntos (`far` com grupos externos distantes; `near` anti-LBA) → bootstrap padrão (1 matriz) → GeneRax (se `--species_tree`) → ortólogos por sobreposição de espécies → teste AU (se `--constraints_dir`).

Critério de "alta confiança" (a aplicar na leitura, não no código): UFBoot ≥ 95 **e** SH-aLRT ≥ 80, estável entre matrizes (completo / só ECD / só quinase / MUSCLE).

## Rodar (servidor)
```bash
screen -S nik_phylo
cd <repo> && git pull
mamba env create -f envs/phylo.yml && mamba env create -f envs/busco.yml   # uma vez
nextflow run main.nf --stage clade -profile server -resume
nextflow run main.nf --stage phylo -profile server -resume \
   --clade_members results/03_clade/clade_members.faa --clade_report results/03_clade/clade_report.tsv
```

## `assets/species.csv`
`species` (Genero_especie) · `group` · `proteome` (URL ou caminho absoluto; `.gz` ok) · `gene_regex` (`none` = proteoma já primário; senão regex com 1 grupo de captura que extrai o ID do gene). **Todos os `proteome` estão vazios** e o pipeline aborta enquanto não forem preenchidos. Phytozome exige login.

## Testado localmente (Python, dados sintéticos)
`longest_isoform`, `dedupe_seqs`, `extract_clade`, `final_prep`, `split_alignment`, `call_orthologs`, `check_names`. **Não testado:** nenhum código Nextflow nem ferramenta externa (sem Java/Nextflow/mamba neste notebook).
