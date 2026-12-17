# Filogenia PHYLO (BUSCO 85%) × GraphRAG/Fases 1–4 do projeto NIK-plataform-interaction
Fontes: grafo `export/nik_reviewed9.edges.tsv` (562 arestas), `fase1/RELATORIO_fase1*.md`, `fase1/orto/ortologos_NIK_genes.tsv`. Tabela completa por sequência: `analysis/graph_vs_tree.tsv` (casamento por k-mers de 8 aa, identidade 0,87–0,98).

> **Correção (17/12):** a comparação abaixo foi feita com a Fase 1 (§14.12/14.13). A Fase 1b (§14.19, 268 seq.) já tinha resolvido NIK2 e NIK5/6; a árvore nova **confirma** a 1b em 30 espécies e acrescenta a datação das duplicações e a correção dos 'SERK2' de tomate.

## 1. Ortologia: árvore antiga (Fase 1, 64 seq., 3 espécies) × árvore nova (424 seq., 30 espécies)
| Ponto | Fase 1 | PHYLO 85% | Resultado |
|---|---|---|---|
| Soja/tomate NIK1, NIK3, NIK4 | claros | clados NIK1/2, NIK3, NIK4; 39/39 sequências de NIK1/3/4 casam com a linhagem esperada | **Confirmado** |
| NIK2 em soja/tomate | "ambíguo" | Soja: 2 cópias (Glyma.01G071700, 02G127800) no clado NIK1/2, distintas das 4 de NIK1. Tomate: 2 cópias (Solyc04g005910, 05g010400). Cópias distintas em todas as eudicotiledôneas centrais | **Resolvido** (a ambiguidade vinha de a duplicação NIK1×NIK2 ser nas eudicotiledôneas centrais, então só funciona com amostragem ampla) |
| NIK5 × NIK6 em soja/tomate | "ambíguo entre os dois"; NCBI chama o grupo de At2g23950 (= NIK5) | Todos caem em NIK5/6, mas NIK5 e NIK6 só são distintas em *Arabidopsis* e *B. rapa* → **soja e tomate não têm NIK5 nem NIK6 separáveis**: é um único grupo NIK5/6 | **Explicado**: a ambiguidade é real e permanente, não limitação da árvore antiga |
| Soja NIK5/6-like quase silenciosos | expressão ≤ 6 TPM | (não testado na árvore) | — |
| "SERK2" de tomate (4 genes) | agrupados como SERK2 | só Solyc04g072570 é SERK; Solyc11g008960 (At5g10290-like), Solyc03g078520 e Solyc05g056370 caem em "outras LRR-II" | **Correção** à Fase 1 |
| "SERK2" de soja (6 genes) | SERK2 | todos no clado SERK | Confirmado |
| Cópias de NIK1 em soja | 4–5 | 4 | Confirmado |

## 2. O que o grafo cobre
- Arestas com NIK1: 70 (62 em *Arabidopsis*; 5 tomate; 2 *N. benthamiana*). NIK2: 13; NIK3: 17; NIK4: 3; NIK5: 2; NIK6: 6 — **todas em *Arabidopsis***; NIK4–6 vêm só do Nat Plants 2026 (PMID 42907491: PEPR1/BAK1/MIK2/BIK1).
- Nenhuma aresta de NIK em soja para NIK2–6; nada em ANA, monocotiledôneas ou basais.

## 3. Consequências
1. **Transferir arestas por linhagem, não por nome.** NIK5 e NIK6 (CIK2/CIK3) são parálogos recentes de Brassicaceae; arestas de NIK5 ou NIK6 em *Arabidopsis* valem para o ortólogo único "NIK5/6" nas outras espécies, sem distinção entre os dois. Soja: Glyma.17G070300 e 02G207400 (KRH02989, KRH72362); tomate: Solyc07g006110.
2. **NIK3 e NIK4 são parálogos antigos (pré-ANA)**: cada aresta de NIK4 (MIK2, BAK1, PEPR1) tem base evolutiva para ser testada em NIK3 e vice-versa, e ambos têm ortólogo em todas as espécies. O grafo tem 17 arestas de NIK3 e só 3 de NIK4: lacuna de literatura, não de conservação.
3. **NIK1 × NIK2 só se separam nas eudicotiledôneas centrais** — sem isso (monocotiledôneas, ANA, *Aquilegia*, *Beta*) há um único co-ortólogo; para arroz/trigo/milho, usar "NIK1/2".
4. **Linhagem mais frágil na filogenia = NIK1/2** (matrizes só de quinase não recuperam o clado). As hipóteses do grafo sobre NIK1 (maior hub: 70 arestas) dependem de NIK1 × NIK2 estarem bem separadas; a separação é boa nas matrizes completas (UFBoot 96–98 para o clado, ortólogos distintos em 13 espécies), mas conferir no domínio de quinase antes de afirmar função específica de NIK1.
5. **Atenção Fases 4–5:** se algum "SERK2/SERK1" de tomate foi tirado do mapeamento da Fase 1, 3 dos 4 podem não ser SERK. Verificar quais IDs de tomate entraram nos pares Protenix (não verifiquei).
6. **Escopo taxonômico do grafo × árvore:** a árvore tem 26 angiospermas e o grafo 6–8 espécies com dados; arroz (37 arestas) ficou **fora** da árvore pelo BUSCO 85% (84,9%) — a corrida de 70% o inclui e deve ser a usada para cruzar com o grafo de arroz.

## 4. Limites
Casamento por k-mer (não exato) e só para as 3 espécies do mapa da Fase 1; o grafo é enviesado a *Arabidopsis* (≈60% das arestas); a árvore não traz função, só ortologia. Resultados da árvore ainda dependem da confirmação em outra CPU.

> **Correção 17/12 (tarde):** "39/39 sequências de NIK1/3/4" está errado: 39 é o total de linhas casadas; 22 são NIK (todas na linhagem esperada, em 85% e 70%), 14 SERK em SERK e 3 de tomate fora de SERK. Ver `artigo.md` §14.26.
