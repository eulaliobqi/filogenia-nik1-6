# nik-phylo — ortólogos de NIK1–NIK6 (clado NIK/CIK da LRR-RLK II)

Pipeline Nextflow que responde a uma pergunta: **quais genes, em cada espécie de planta, são os ortólogos de NIK1 a NIK6 de *Arabidopsis*, e com que confiança?**

Este repositório tem **tudo** para refazer a análise do artigo: o pipeline (`main.nf`, `modules/`, `bin/`), os scripts de figuras e conferência (`analysis/`) e as figuras finais (`figures_frontiers/`, em português, e `figures_frontiers_en/`, em inglês).

> **Nomenclatura.** NIK1 (At5g16000, CIK5), NIK2 (At3g25560, CIK6) e NIK3 (At1g60800, CIK1) são as NIK já caracterizadas. NIK4 (At5g45780, CIK4), NIK5 (At2g23950, CIK2) e NIK6 (At4g30520, CIK3) seguem a nomenclatura de Zhu et al. 2026, *Nat Plants* (doi:10.1038/s41477-026-02439-w). Os nomes CIK1–6 vêm do UniProt.

---

## 1. Resultado em uma olhada (corrida oficial: BUSCO ≥ 70%)

| Item | Valor |
|---|---|
| Proteomas | 36 (todos com BUSCO completo ≥ 70%); 34 contribuem ao clado LRR-II |
| Clado LRR-II extraído | 367 sequências: 215 NIK/CIK (30 angiospermas), 130 SERK, 22 outras LRR-II |
| Clado NIK/CIK | monofilético, SH-aLRT/UFBoot **99,4/100** |
| Quatro linhagens | NIK1/2 (95,5/98) · NIK5/6 (100/100) · NIK3 (99,8/100) · NIK4 (100/100) |
| Topologia | ((NIK3, NIK4), (NIK1/2, NIK5/6)); NIK3+NIK4 com suporte **moderado** (86,3/78) |
| Duplicações | NIK3×NIK4 anterior às angiospermas atuais · NIK1×NIK2 nas eudicotiledôneas centrais · NIK5×NIK6 só em Brassicaceae (*A. thaliana*, *B. rapa*) |
| Ausência | nenhuma NIK/CIK em *Marchantia*, *Physcomitrium*, *Selaginella*, *Ceratopteris* |
| Modelo | Q.plant+G4 (IQ-TREE 2.3.6), UFBoot2 e SH-aLRT com 1.000 réplicas |

## 2. Conceitos em 30 segundos

- **Ortólogo**: genes que divergiram por *especiação* (a mesma função em espécies diferentes). **Parálogo**: divergiram por *duplicação*. **Co-ortólogo**: um gene é ortólogo de mais de uma NIK (aparece quando a duplicação é mais recente que a espécie, ex.: arroz tem um gene só para NIK1 e NIK2).
- **SERK**: subfamília irmã das NIK dentro da LRR-RLK II; serve de "vizinhança" para saber onde termina o clado NIK/CIK.
- **UFBoot2 / SH-aLRT**: duas medidas de suporte de um ramo. Cada nó da árvore recebe `SH-aLRT/UFBoot`. **Alta confiança = UFBoot ≥ 95 e SH-aLRT ≥ 80.**
- **BUSCO**: mede se o proteoma está completo (um proteoma incompleto parece "perda de gene").
- **Grupo externo (outgroup)**: sequências usadas para enraizar a árvore. *near* = SERK; *far* = SERK + BRI1, FLS2, HAESA, ERECTA, CLV1.

## 3. Fluxo analítico

```mermaid
flowchart TD
    A["species.csv + queries.faa<br/>36 proteomas · 6 NIK/CIK + 5 SERK + 5 LRR-RLK vizinhas"] --> B
    subgraph E1["ETAPA 1 · --stage clade  (quem são os candidatos?)"]
      B["1. Isoforma mais longa por gene"] --> C["2. BUSCO ≥ 70%"]
      C --> D["3. Candidatos: DIAMOND + HMMER"]
      D --> F["4. Árvore ampla rápida<br/>MAFFT + ClipKIT + FastTree"]
      F --> G["5. Extrai o clado LRR-II<br/>+ relatório de curadoria"]
    end
    G --> H{{"CURADORIA HUMANA<br/>ler clade_summary.txt e clade_report.tsv<br/>opcional: --exclude ids.txt"}}
    H --> I
    subgraph E2["ETAPA 2 · --stage phylo  (com que confiança?)"]
      I["6. Conjunto final (367 sequências)"] --> J["7. MAFFT L-INS-i + ClipKIT"]
      J --> K["8. IQ-TREE 2: ModelFinder → Q.plant+G4<br/>UFBoot2 + SH-aLRT"]
      K --> L["9. Ortólogos por sobreposição de espécies"]
    end
    L --> M
    subgraph E3["ETAPA 3 · analysis/  (figuras e conferência)"]
      M["10. figs_frontiers.py → Figuras 1–3 e S1"] --> N["11. audit.py → recalcula cada número do texto"]
    end
```

### Etapa 1 — `--stage clade`: "quem são os candidatos?"

| Passo | O que faz | Por quê |
|---|---|---|
| 1. `PREP_PROTEOME` | Baixa o proteoma, extrai o ID do gene e mantém a **isoforma mais longa** | Isoformas inflam a contagem de cópias |
| 2. `BUSCO` | Mede completude (`viridiplantae_odb10`); abaixo de `busco_min_complete` (70) o proteoma sai | Proteoma incompleto parece "perda de gene" |
| 3. `SEARCH_DIAMOND` + `SEARCH_HMM` | Candidatos por similaridade (E ≤ 1e-10, cobertura ≥ 50%, 25 alvos/isca) **e** por perfil de domínio (HMM das NIK/CIK+SERK, 40 melhores); une os dois | Um método sozinho perde sequências divergentes |
| 4. `BROAD_ALIGN` + `TRIM` + `FASTTREE` | Árvore ampla, rápida, enraizada em BRI1 | Serve só para localizar o clado, não para inferir |
| 5. `EXTRACT_CLADE` | Recorta o menor clado com as 6 NIK/CIK e as 5 SERK de *Arabidopsis*; escreve `clade_summary.txt`, `clade_report.tsv`, `clade_species_counts.tsv` | Nada é descartado sozinho: ramos longos só são **sinalizados** |

**Curadoria (você):** ler os três arquivos. Conferir se as 6 NIK/CIK e as SERK estão no clado, quais espécies o BUSCO barrou e se há ramos longos suspeitos. Se precisar, passe `--exclude ids.txt` (1 ID por linha; as iscas nunca são removidas).

> **Atenção ao suporte do nó LRR-II.** Na árvore ampla da corrida oficial esse nó tem suporte local 0,000 (`support_lrr2` em `clade_summary.txt`). Por isso o clado contém as NIK/CIK, as SERK e sequências de plantas sem sementes, mas **não** as demais LRR-II de plantas com sementes. Isso afeta o contexto LRR-II amplo, não as relações internas do clado NIK/CIK.

### Etapa 2 — `--stage phylo`: "com que confiança?"

**A árvore do artigo** é a da matriz de referência `full_near_trim`:

1. **Alinhamento**: MAFFT L-INS-i (`--localpair --maxiterate 1000`) das 367 sequências.
2. **Poda**: ClipKIT `smart-gap` → 1.180 sítios (691 informativos).
3. **Modelo**: ModelFinder (LG, WAG, JTT, Q.plant, Q.pfam; +G e +R até 4 categorias) escolhe por BIC → **Q.plant+G4**.
4. **Árvore**: IQ-TREE 2.3.6, UFBoot2 (1.000) e SH-aLRT (1.000), semente fixa 20261214.
5. **Ortólogos** (`CALL_ORTHOLOGS`, `bin/call_orthologs.py`): enraíza a árvore acima do clado SERK e declara ortólogos por **sobreposição de espécies** (nó de especiação = as duas subárvores não compartilham espécies). Escreve `iqtree_matrix.tsv` (espécie × NIK1–6), `*_by_query.tsv`, `*_role_changes.tsv` (genes cujo papel mudou entre a árvore ampla e a de ML) e `*_unassigned.tsv`.

**Checagens de robustez (opcionais).** O pipeline também gera 10 matrizes extras, que **não** entram no texto do artigo, para quem quiser testar se a árvore resiste a escolhas metodológicas:

| Eixo | Opções |
|---|---|
| Região | `full` (proteína inteira) · `ecd` (extracelular) · `kin` (quinase) |
| Grupo externo | `near` (SERK) · `far` (+ BRI1, FLS2, HAESA, ERECTA, CLV1) |
| Alinhador / poda | MAFFT L-INS-i · MUSCLE 5 · com/sem ClipKIT |

Matrizes: `full_near_trim` (**referência**), `full_near_muscle_trim`, `full_far_trim`, `full_far_muscle_trim`, `full_far_raw`, `ecd_near_trim`, `ecd_near_muscle_trim`, `kin_near_trim`, `kin_near_muscle_trim`, `kin_far_trim`, `kin_far_muscle_trim`. O ModelFinder roda só na referência; as outras reaproveitam o modelo.

**Opcionais avançados:** `--species_tree` liga o GeneRax (reconciliação gene×espécie); `--constraints_dir` liga o teste AU para hipóteses topológicas. Não foram usados no artigo.

### Etapa 3 — figuras e conferência (`analysis/`)

| Script | Para que serve |
|---|---|
| `figs_frontiers.py` | Figuras no formato Frontiers (180 mm, Arial, PNG 600 dpi + 300 dpi, PDF vetorial, TIFF): Figura 1 (árvore circular + espécies elegíveis), 2 (árvore colapsada com comprimentos de ramo), 3 (cópias por espécie), S1 (circular do clado NIK/CIK com espécies) |
| `audit.py` | **Recalcula do zero** cada número citado em Métodos/Resultados a partir das árvores e tabelas e imprime `OK`/`ERRO` |
| `AUDITORIA_2026-12-17.md` | Relatório da auditoria: erros achados e corrigidos, o que foi conferido, o que não é verificável |
| `figs70.py`, `res70_summary.py`, `compare_runs.py`, `fig5_compare.py`, … | Versões anteriores das figuras e análises de sensibilidade; úteis para consulta |

Pré-requisito das figuras: copiar o resultado da corrida para `res70/results_full/` (subpastas `03_clade`, `04_final_set`, `05_trees`, `07_orthologs`) e `res70/{assets_species70.csv,busco_summary.tsv}`; essa pasta é grande e fica fora do Git.

```bash
# português
python analysis/figs_frontiers.py
# inglês (rótulos traduzidos) -> figures_frontiers_en/
FIGLANG=en python analysis/figs_frontiers.py
# conferir os números do texto
python analysis/audit.py
```
(No Windows, use `PYTHONIOENCODING=utf-8`. Não use `python -I`, que impede o matplotlib de achar as fontes.)

## 4. Como ler os resultados

| Pergunta | Onde olhar | Regra prática |
|---|---|---|
| Um clado é confiável? | Rótulo `SH-aLRT/UFBoot` do nó | Alta confiança = UFBoot ≥ 95 **e** SH-aLRT ≥ 80 |
| Quantas cópias por espécie? | `07_orthologs/iqtree_matrix.tsv` | `;` = co-ortólogos; `-` = ausência (checar o BUSCO antes de chamar de "perda") |
| Duplicação antiga ou recente? | Em quantas espécies as cópias são distintas | Distintas em todas as espécies ⇒ anterior à radiação; só num grupo ⇒ recente |
| O que ficou fora do clado? | `03_clade/clade_report.tsv` | Ver o papel de cada sequência e os ramos longos sinalizados |

## 5. Rodar (servidor)

```bash
screen -S nik_phylo                      # sempre: Nextflow em background morre sem screen
cd <repo> && git pull                    # sempre sincronizar antes
mamba env create -f envs/phylo.yml && mamba env create -f envs/busco.yml   # uma vez
nextflow run main.nf --stage clade -profile server -resume
# ... curadoria (ver Etapa 1) ...
nextflow run main.nf --stage phylo -profile server -resume \
   --clade_members results/03_clade/clade_members.faa --clade_report results/03_clade/clade_report.tsv
```
- Servidor compartilhado ou instável: `-c conf/lowload.config` limita a carga.
- O Nextflow 26.x estrito não aceita `-entry`; por isso o `--stage`.
- O limiar de BUSCO padrão é 70 (`--busco_min_complete`); para outro valor, use outro `--outdir` para não misturar corridas.

### Pastas de saída (`results/`)
`01_proteomes` · `02_broad_tree` · `03_clade` (curadoria) · `04_final_set` (alinhamentos, `roles.tsv`) · `05_trees` (uma pasta por matriz: `.treefile`, `.contree`, `.iqtree`, `.log`) · `07_orthologs` · `pipeline_info`.

### `assets/species.csv`
`species` (Genero_especie) · `group` · `proteome` (URL ou caminho; `.gz` ok) · `gene_regex` (`none` = proteoma já primário; senão regex com 1 grupo de captura) · `gene_map` (tabela gene↔proteína). Phytozome exige login.

## 6. Armadilhas já encontradas (e como estão tratadas)

- *Grupo externo com sequência idêntica descartada* quebrava o `-o` do IQ-TREE → `bin/filter_og.py` filtra e só avisa se algum membro sumiu.
- *Sequências só-gap após o ClipKIT* (matrizes ECD) derrubavam o IQ-TREE → `bin/drop_empty.py` + processo `IQTREE_FIXED_CLEAN` (parâmetro `drop_empty`).
- *Rótulos de suporte trocavam de ramo ao reenraizar* → `bin/support_reroot.py` indexa o suporte pela bipartição.
- *GeneRax 2.1.3 do bioconda* dá erro por asserts → usar o binário compilado em Release (`generax_bin`).
- *Editar o bloco `script` de um processo invalida o cache do `-resume`* → criar um **processo novo** em vez de editar.
- *Bootstrap padrão* (`IQTREE_BS`) está com `errorStrategy 'ignore'` (segfault no iqtree2 2.3.6 nessa matriz) → o artigo **não** usa bootstrap padrão.

## 7. Limites conhecidos

- Sem gimnospermas, a origem do clado NIK/CIK não é datável (só "ausente nas espécies sem sementes analisadas").
- O grupo externo é só de SERK de plantas com sementes; SERKs de briófitas ficam fora do clado SERK com suporte fraco.
- O nó LRR-II da árvore ampla tem suporte 0,000: o clado não inclui as demais LRR-II de plantas com sementes (ver Etapa 1).
- Sem `--species_tree`, a ortologia vem só do padrão de cópias na árvore de genes (sem reconciliação).
- Uma sequência de *Oryza sativa* (Os06t0225300-01), classificada como "outra LRR-II" na árvore ampla, cai dentro do clado SERK na árvore de ML (reclassificada em `*_role_changes.tsv`).
- Resultados gerados numa CPU com histórico de Machine Check: confirmar em outra máquina antes de uso definitivo.
- Citações bibliográficas das ferramentas foram conferidas no CrossRef (ver `analysis/AUDITORIA_2026-12-17.md`); o BUSCO 2021 descreve a versão 5 e a análise usou a 6.1.0.

## 8. Estrutura do repositório

```
main.nf  nextflow.config  conf/      pipeline e perfis
modules/  clade.nf  phylo.nf         processos Nextflow
bin/                                 scripts auxiliares (extract_clade, call_orthologs, ...)
envs/                                ambientes mamba (phylo, busco)
assets/                              species.csv, queries.faa, queries_domains.tsv
analysis/                            figuras, auditoria e tabelas de conferência
figures_frontiers/  figures_frontiers_en/   figuras finais (pt/en)
test/                                dados mínimos de teste
```
