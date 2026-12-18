# Auditoria de Métodos, Resultados e figuras (17/12/2026)

Método: `analysis/audit.py` recalcula das árvores (`res70/`, `res85/`), tabelas e do servidor cada número do Word; parâmetros conferidos contra `modules/*.nf`, `nextflow.config`, `bin/*.py`; versões e tamanhos de matriz lidos no servidor (`~/nik_phylo/results_full70`, `work_full/conda`); referências no CrossRef; nomes NIK/CIK no texto completo local (Zhu 2026) e nos nomes UniProt.

## Erros encontrados e corrigidos
| # | Afirmação antiga | Correto | Onde |
|---|---|---|---|
| 1 | 22 outras LRR-II "todas de plantas sem sementes" | 21 sem sementes (Selaginella 8, Physcomitrium 6, Ceratopteris 4, Marchantia 3) + 1 de *O. sativa* (Os06t0225300-01) | docx 3.1, Fig. 2/3 legendas, artigo.md |
| 2 | SERK* = 130 SERK + 1 não-semente | 130 SERK + a sequência de arroz acima (131 folhas) | Fig. 4 legenda, artigo.md |
| 3 | rótulo de legenda "Outras LRR-II (sem sementes)" | "Outras LRR-II" (inclui a de arroz) | figuras |
| 4 | RF completas × quinase = 0,29–0,39 | 0,37–0,39; completas × ECD 0,29–0,34; ECD × quinase 0,50–0,51 | docx 3.3 |
| 5 | "suporte do clado igual ou maior em 70%" | difere até 7 pontos (matriz 4: 100→93; matriz 8: 97→95; 10: 96→95), exceto matriz 7 (68→97); só NIK1/2+NIK5/6 é sempre ≥ | docx 3.4 |
| 6 | 180 células (30 espécies × 6), 170 idênticas | 156 células (26 angiospermas comuns × 6), 146 idênticas, 10 diferentes (as 4 não-sementes só têm ortólogo-placeholder) | docx 3.4, artigo.md |
| 7 | *Beta* co-ortóloga de NIK1/NIK2 | *Beta* não tem ortólogo de NIK1; só NIK2 | docx 3.2 |
| 8 | "NIK4–6 são designações adotadas neste trabalho" | nomenclatura de Zhu et al. 2026 (Nat Plants): NIK4=At5g45780/CIK4, NIK5=At2g23950/CIK2, NIK6=At4g30520/CIK3 | docx 2.1 |
| 9 | k-mers "de 8 aminoácidos" | não verificável (script não está no repositório); removido o "8" | docx 2.4 |
| 10 | 37 arestas de arroz "todas RLK/SERK" | nenhuma NIK/CIK (confirmado); os nós incluem também XA21, proteínas do RSV, PIN1a etc. | docx 3.5 |
| 11 | "NIK3+NIK4 menor suporte" | só vale entre as completas (74–83); ECD/quinase têm NIK1/2 mais baixo (48–77) | docx 3.3 |
| 12 | 3 SERK2 de tomate "não são SERK" | fora do clado SERK (outras LRR-II em 85%, ausentes do clado em 70%) | docx 3.5 |
| 13 | Table 2: coluna "Duplicação" de NIK4 | reescrita ("Idem, par NIK3 × NIK4") | docx |

## Conferido e correto
36 proteomas e composição por grupo; BUSCO 71,3–100 e os 5 excluídos a 85%; 367/215/130/22 sequências; 34 espécies no clado, 30 com NIK/CIK; n, espécies e SH-aLRT/UFBoot das 4 linhagens e dos 3 agrupamentos; NIK3×NIK4 distintas em 30/30, NIK1×NIK2 em 14 (10 rosídeas, 3 astéridas, *Vitis*), NIK5×NIK6 só *A. thaliana* e *B. rapa*; cópias de Musa, Triticum, Aquilegia, Glycine, arroz; UFBoot por matriz (clado 93–100; NIK1/2 completas 97–99, ECD 48–77; NIK3 ECD 70–80; NIK4, NIK5/6 99–100; NIK3+NIK4 64–88); RF 0,01–0,11 e 0,16–0,20; 362 folhas comuns; RF 85×70 = 0,07–0,13 / 0,17–0,27; 85%: 187/117/120, 14 genes de *Arabidopsis* (faltam At5g10290, At5g63710, At5g65240), modelo Q.plant+R4; 70%: Q.plant+G4, 1.180 sítios, 691 informativos, ECD 325 sítios (362 seq.), ECD-MUSCLE 268 sítios (363 seq.), quinase 303 sítios; parâmetros DIAMOND/HMMER/MAFFT/ClipKIT/FastTree/IQ-TREE iguais aos módulos; sem bootstrap padrão (`IQTREE_BS` ignorado, nenhuma pasta `_bs`); versões no servidor: DIAMOND 2.2.9, HMMER 3.4, MAFFT 7.526, MUSCLE 5.3, ClipKIT 2.17.0, FastTree 2.2.0, IQ-TREE 2.3.6, BUSCO 6.1.0; 22/22 NIK soja+tomate na linhagem certa (6/4/5/3/4), 14/17 SERK; grafo v10 = 561 arestas, 37 de arroz, 0 NIK/CIK; as 5 figuras usam os mesmos dados recalculados.

## Referências de software (CrossRef)
Todas as 12 existem com autores, volume e páginas conferidos (DOIs: DIAMOND 10.1038/s41592-021-01101-x; HMMER 10.1371/journal.pcbi.1002195; MUSCLE5 10.1038/s41467-022-34630-w; SH-aLRT 10.1093/sysbio/syq010; UFBoot2 10.1093/molbev/msx281; ModelFinder 10.1038/nmeth.4285; MAFFT 10.1093/molbev/mst010; BUSCO 10.1093/molbev/msab199; IQ-TREE 2 10.1093/molbev/msaa015; QMaker 10.1093/sysbio/syab010; FastTree 2 10.1371/journal.pone.0009490; ClipKIT 10.1371/journal.pbio.3001007). Ressalva: Manni 2021 descreve o BUSCO 5; a análise usou 6.1.0.

## Não verificável
- Texto completo de Cui 2018, Hu 2022 e Li 2026 (sem acesso aberto): a ponte CIK1–6 × At vem dos nomes UniProt dos locos (CIK1 At1g60800, CIK2 At2g23950, CIK3 At4g30520, CIK4 At5g45780, CIK5 At5g16000, CIK6 At3g25560), coerente com Zhu 2026 para NIK4–6.
- k-mer (tamanho) e Fase 1/GraphRAG vêm de scripts fora deste repositório.
- Reprodução em outra CPU continua pendente.
