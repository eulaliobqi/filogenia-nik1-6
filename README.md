# nik-phylo — ortólogos de NIK1–NIK6 (clado NIK/CIK da LRR-RLK II)

Pipeline Nextflow que responde a uma pergunta: **quais genes, em cada espécie de planta, são os ortólogos de NIK1 a NIK6 de *Arabidopsis*, e com que confiança?**

> **Nomenclatura.** NIK1–3 usam os nomes do UniProt (= CIK5, CIK6, CIK1). **NIK4–6 (= CIK4, CIK2, CIK3) são nomes do autor**, não do UniProt (CIK2 = CLERK, CIK3 = SARK). Declarar isso nos Métodos.

## 1. A ideia em um parágrafo

NIK1–6 pertencem à subfamília II das LRR-RLK, junto com os **SERK** (BAK1 etc.). Para achar ortólogos de forma confiável não basta um BLAST: é preciso (i) reunir todos os candidatos de muitas espécies, (ii) construir uma árvore ampla para isolar só o clado de interesse, (iii) refazer o alinhamento e a árvore com cuidado, em **várias versões dos dados**, para ver o que resiste a escolhas metodológicas, e (iv) só então chamar ortólogos. Por isso o fluxo tem duas etapas, com uma **parada para curadoria humana** no meio.

## 2. Fluxo analítico

```mermaid
flowchart TD
    A[species.csv + queries.faa<br/>36 proteomas, 6 NIK + SERKs + grupos externos] --> B
    subgraph E1["ETAPA 1 · --stage clade"]
      B[1. Proteoma primário<br/>isoforma mais longa por gene] --> C[2. BUSCO<br/>descarta proteomas incompletos]
      C --> D[3. Busca de candidatos<br/>DIAMOND ∪ HMMER]
      D --> F[4. Árvore ampla<br/>MAFFT + ClipKIT + FastTree]
      F --> G[5. Extrai o clado LRR-II<br/>+ relatório de curadoria]
    end
    G --> H{{"CURADORIA HUMANA<br/>ler clade_summary.txt / clade_report.tsv<br/>opcional: --exclude ids.txt"}}
    H --> I
    subgraph E2["ETAPA 2 · --stage phylo"]
      I[6. Conjunto final<br/>near = SERK/LRR-II · far = + BRI1, FLS2...] --> J[7. Alinhamentos<br/>MAFFT L-INS-i e MUSCLE5]
      J --> K[8. Divide em regiões<br/>ECD · quinase · completo]
      K --> L[9. ClipKIT<br/>11 matrizes]
      L --> M[10. IQ-TREE 2<br/>ModelFinder na referência;<br/>mesmo modelo nas demais<br/>UFBoot2 + SH-aLRT]
      M --> N[11. Ortólogos<br/>sobreposição de espécies<br/>na árvore de ML]
      M -.opcional.-> O[GeneRax com árvore de espécies<br/>teste AU com restrições]
    end
    N --> P[12. Interpretação<br/>suporte, concordância entre matrizes, cópias por espécie]
```

### Etapa 1 — `--stage clade`: "quem são os candidatos?"
| Passo | O que faz | Por quê |
|---|---|---|
| 1. `PREP_PROTEOME` | Baixa o proteoma, extrai o ID do gene (`gene_regex` ou `gene_map`) e mantém a **isoforma mais longa** | Isoformas inflam as contagens de cópias |
| 2. `BUSCO` | Mede completude (`viridiplantae_odb10`); espécies abaixo de `busco_min_complete` (85%) saem | Proteoma incompleto parece "perda de gene" |
| 3. `SEARCH_DIAMOND` + `SEARCH_HMM` | Candidatos por similaridade **e** por perfil de domínio; une os dois | Um método sozinho perde divergentes |
| 4. `BROAD_ALIGN` + `TRIM` + `FASTTREE` | Árvore ampla, rápida, de todos os candidatos | Serve só para localizar o clado, não para inferir |
| 5. `EXTRACT_CLADE` | Recorta o clado LRR-II e escreve `clade_summary.txt`, `clade_report.tsv`, `clade_species_counts.tsv` | Nada é descartado sozinho: ramos longos só são **sinalizados** |

**Curadoria (você):** ler os três arquivos. Conferir se as 6 queries e os SERKs estão no clado, quais espécies foram barradas pelo BUSCO e se há ramos longos suspeitos. Se precisar, passe `--exclude ids.txt` (1 ID por linha; as queries nunca são removidas).

### Etapa 2 — `--stage phylo`: "com que confiança?"
A ideia central é **não depender de uma única árvore**. O pipeline gera **11 matrizes** variando três escolhas:

| Eixo | Opções | Pergunta que responde |
|---|---|---|
| Região | `full` (proteína inteira) · `ecd` (extracelular) · `kin` (quinase) | A relação vem do domínio de ligante ou do de quinase? |
| Grupo externo | `near` (só SERK/outras LRR-II) · `far` (+ BRI1, FLS2, HAESA, ERECTA, CLV1) | Um grupo externo distante cria atração de ramos longos? (*near* é o anti-LBA) |
| Alinhador / poda | MAFFT L-INS-i · MUSCLE5 · com/sem ClipKIT | O resultado depende do alinhamento? |

Matrizes: `full_near_trim` (**referência**), `full_near_muscle_trim`, `full_far_trim`, `full_far_muscle_trim`, `full_far_raw`, `ecd_near_trim`, `ecd_near_muscle_trim`, `kin_near_trim`, `kin_near_muscle_trim`, `kin_far_trim`, `kin_far_muscle_trim`.

1. **ModelFinder só na matriz de referência** (na corrida com BUSCO 85%: Q.plant+R4); as outras 10 reaproveitam o modelo. Rodar ModelFinder completo em todas custa horas sem mudar o resultado.
2. **IQ-TREE 2.3.6** com UFBoot2 (1000) e SH-aLRT (1000). Cada nó fica rotulado `SH-aLRT/UFBoot`.
3. **`CALL_ORTHOLOGS`** (`bin/call_orthologs.py`): enraíza na árvore de ML pelo clado SERK e declara ortólogos por **sobreposição de espécies** (nó de especiação = as duas subárvores compartilham espécies). Escreve `iqtree_matrix.tsv` (espécie × NIK1–6), `*_by_query.tsv`, `*_role_changes.tsv` (genes cujo papel mudou entre a árvore ampla e a de ML) e `*_unassigned.tsv`.
4. **Opcionais:** `--species_tree` liga o GeneRax (reconciliação gene×espécie); `--constraints_dir` liga o teste AU para hipóteses topológicas.

## 3. Como ler os resultados

| Pergunta | Onde olhar | Regra prática |
|---|---|---|
| Um clado é confiável? | Rótulo `SH-aLRT/UFBoot` do nó | **Alta confiança** = UFBoot ≥ 95 **e** SH-aLRT ≥ 80 |
| Resiste a escolhas metodológicas? | Presença e suporte do clado nas 11 matrizes | Alta confiança só se estável entre `full`, `kin` e MUSCLE |
| As árvores concordam entre si? | Distância Robinson-Foulds normalizada entre matrizes | Matrizes `full` próximas entre si; `ecd` e `kin` divergem porque cada região tem pouca informação |
| Quantas cópias por espécie? | `07_orthologs/iqtree_matrix.tsv` | `;` = co-ortólogos; `-` = ausência (checar BUSCO antes de chamar de "perda") |
| Duplicação antiga ou recente? | Em quantas espécies as cópias são distintas | Distintas em todas as espécies ⇒ anterior à radiação; só num grupo ⇒ recente |

**Armadilhas já encontradas** (e como estão tratadas):
- *Outgroup com sequência idêntica descartada* quebrava o `-o` do IQ-TREE → `bin/filter_og.py` filtra o grupo externo e só avisa se algum membro sumiu.
- *Sequências só-gap após o ClipKIT* (matrizes ECD) derrubavam o IQ-TREE → `bin/drop_empty.py` + processo `IQTREE_FIXED_CLEAN` (parâmetro `drop_empty`). Declarar nos Métodos: o grupo externo tem 114–115 sequências nessas duas matrizes, não 117.
- *Rótulos de suporte trocavam de ramo ao reenraizar* → `bin/support_reroot.py` indexa o suporte pela bipartição.
- *GeneRax 2.1.3 do bioconda* dá erro por asserts com efeito colateral → usar o binário compilado em Release (`generax_bin`).
- *Editar o bloco `script` de um processo invalida o cache do `-resume`* → criar um **processo novo** em vez de editar (foi o motivo do `IQTREE_FIXED_CLEAN`).

## 4. Rodar (servidor)

```bash
screen -S nik_phylo                      # sempre: Nextflow em background morre sem screen
cd <repo> && git pull                    # sempre sincronizar antes
mamba env create -f envs/phylo.yml && mamba env create -f envs/busco.yml   # uma vez
nextflow run main.nf --stage clade -profile server -resume
# ... curadoria ...
nextflow run main.nf --stage phylo -profile server -resume \
   --clade_members results/03_clade/clade_members.faa --clade_report results/03_clade/clade_report.tsv
```
- Servidor compartilhado ou instável: `-c conf/lowload.config` limita a carga.
- Variar a completude mínima: `--busco_min_complete 70 --outdir results_full70` (para comparar com 85%).
- O Nextflow 26.x estrito não aceita `-entry`; por isso o `--stage`.

### Pastas de saída (`results/`)
`01_proteomes` · `02_broad_tree` · `03_clade` (curadoria) · `04_final_set` (alinhamentos, `roles.tsv`) · `05_trees` (uma pasta por matriz: `.treefile`, `.contree`, `.iqtree`, `.log`) · `07_orthologs` · `pipeline_info` (relatórios do Nextflow).

### `assets/species.csv`
`species` (Genero_especie) · `group` · `proteome` (URL ou caminho; `.gz` ok) · `gene_regex` (`none` = proteoma já primário; senão regex com 1 grupo de captura) · `gene_map` (tabela gene↔proteína, p.ex. feature table do RefSeq). Phytozome exige login.

## 5. Limites conhecidos
- O grupo externo padrão é só de SERK de plantas com semente; SERKs de briófitas ficam fora do clado SERK com suporte fraco ⇒ a base da árvore não está resolvida.
- Sem gimnospermas, a origem do clado NIK/CIK não é datável.
- Sem `--species_tree`, a ortologia vem só do padrão de cópias na árvore de genes (sem reconciliação).
- Resultados gerados numa CPU com histórico de Machine Check devem ser confirmados em outra máquina antes de uso em artigo.
- Nenhuma citação bibliográfica foi conferida automaticamente: revisar ModelFinder, UFBoot2, MAFFT, ClipKIT, IQ-TREE 2 e GeneRax antes de submeter.
