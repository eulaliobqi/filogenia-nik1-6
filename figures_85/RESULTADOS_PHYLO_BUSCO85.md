# PHYLO (BUSCO 85%) — interpretação dos resultados e confronto com a literatura
Dados: `res85/results_full` (corrida de 16/12/2026, servidor 200.235.143.10). Scripts: `analysis/`. Figuras: `figures_85/`.
**Ressalva geral:** resultados gerados numa CPU com histórico de Machine Check; confirmar em outra máquina antes de usar no artigo.

## 1. O que a corrida contém
- 30 espécies (36 – 5 reprovadas no BUSCO 85%: *Oryza sativa*, *Dioscorea rotundata*, *Solanum tuberosum*, *Asparagus officinalis*, *Chara braunii* – menos *Klebsormidium*, que não entrou no clado). Sem gimnospermas.
- Clado LRR-II: 424 sequências = 187 NIK/CIK + 118 SERK (117 + 1) + 119 outras LRR-II. 11 matrizes (completa/ECD/quinase × near/far × MAFFT/MUSCLE), modelo Q.plant+R4.
- Árvore de referência: `full_near_trim` (424 seq., 1197 sítios), enraizada nos SERKs; suporte = SH-aLRT/UFBoot2.

## 2. Resultados
1. **O clado NIK/CIK é monofilético** (100/100), com 187 sequências de 26 angiospermas. Todas as 6 queries de *Arabidopsis* caem nele. Recuperado em todas as 5 matrizes completas (UFBoot 100) e nas de quinase (94–97).
2. **Quatro linhagens**, todas com UFBoot 100: NIK3 (CIK1), NIK4 (CIK4), NIK1/2 (CIK5/6) e NIK5/6 (CIK2/3).
   Topologia: ((NIK3, NIK4) 92/90, (NIK1/2, NIK5/6) 100/100) 100/100.
3. **Idade das duplicações** (matriz de ortólogos, 30 espécies):
   - NIK3 × NIK4: cópias distintas em **todas as 26 angiospermas**, inclusive *Amborella* e *Nymphaea* → duplicação anterior à divergência das angiospermas atuais (ANA).
   - NIK1 × NIK2: cópias distintas só nas **eudicotiledôneas centrais** (13 espécies, de *Vitis* a rosídeas e astéridas); monocotiledôneas, ANA, *Aquilegia* e *Beta* têm co-ortólogas → duplicação nas eudicotiledôneas centrais.
   - NIK5 × NIK6: distintas **só em *Arabidopsis* e *Brassica rapa*** → duplicação restrita às Brassicaceae/Brassica. Nas demais, um único ortólogo (CIK2/CIK3 do *Arabidopsis* são parálogos recentes).
4. **Distribuição**: nenhum NIK/CIK em *Marchantia*, *Physcomitrium*, *Selaginella* ou *Ceratopteris*. As irmãs do clado são sequências de briófitas/licófita/samambaia (*Physcomitrium* ×3, 100/100; *Ceratopteris* ×3; *Selaginella* ×2; *Marchantia* ×1) com ordem de ramificação fraca (UFBoot 53–70).
   Expansões: *Musa* (7 NIK1/2), *Triticum* (poliploide, 3 cópias de cada), *Aquilegia* (6 NIK1/2, 4 NIK3), *Glycine* (6 NIK1/2). Perda de NIK5/6 em *Ananas*.
5. **Robustez entre matrizes** (Fig. 3): as 5 completas concordam (RF normalizado 4–14%); as 4 de quinase concordam entre si (16–24%) e divergem das completas (35–39%). A matriz só de ECD **não recupera** o clado NIK (informação insuficiente). A linhagem mais frágil é NIK1/2 (ausente ou ≤70 nas de quinase) e o par NIK3+NIK4 (84–91).
6. **Mudança de papel**: 1 sequência de *Manihot* (Manes.08G074100) passou de "outra LRR-II" (árvore ampla) para SERK na árvore de ML.

## 3. Confronto com a literatura (só o que foi verificado no PubMed/Consensus)
| Achado desta corrida | Literatura | Concordância |
|---|---|---|
| 14 genes LRR-II no *Arabidopsis* (6 NIK/CIK + 5 SERK + 3 outros) | Sampaio et al. 2025 (Front Plant Sci): 14 LRRII-RLK em 4 grupos (NIK, SERK, CIK, ...) | ✔ mesmo número |
| NIK1, NIK2, NIK3 formam um grupo | Fontes et al. 2004 (Genes Dev, doi 10.1101/gad.1245904): NSP interage com NIK1, NIK2, NIK3; perda de NIK1 e NIK3 eleva a infecção | ✔ parcial. Na árvore, NIK1/2 e NIK3 estão em **linhagens distintas**; a "família NIK" é parafilética em relação aos CIKs |
| NIK1 → supressão global da tradução (RPL10/LIMYB) | Zorzatto et al. 2015 (Nature, doi 10.1038/nature14171) | Contexto: os ortólogos de NIK1 (clado NIK1/2) estão em todas as espécies analisadas, com cópia distinta de NIK2 nas eudicotiledôneas centrais → hipótese testável para culturas |
| Três subgrupos LRR-II em *Marchantia*, conservados em plantas terrestres; MpCIK | Takahashi et al. 2021 (Front Plant Sci) | ✔ *Marchantia* tem 3 sequências em 3 posições distintas: Mp7g09160 (76–80% de identidade com AtSERK1/3 → SERK), Mp7g14210 (irmã do clado NIK/CIK → candidata a MpCIK) e Mp7g15980 (clado "outras LRR-II"). A atribuição a MpCIK **não foi conferida** pelos IDs do artigo |
| Um único SERK em *Marchantia*, conservado em plantas terrestres | Yan et al. 2025 (Curr Biol, doi 10.1016/j.cub.2025.03.072) | ✔ em sequência; ✘ na árvore (ver ressalva 1 abaixo) |
| Duplicações antigas de RLK antes da divergência vasculares/avasculares | Sasaki et al. 2007 (Gene, doi 10.1016/j.gene.2007.07.009) | ✔ compatível com as linhagens LRR-II de não-sementes |
| SERKs formam pares funcionais, não redundantes entre vias | Albrecht et al. 2008 (Plant Physiol, doi 10.1104/pp.108.123216) | Tangencial: SERK é o grupo externo; 117 sequências / 26 espécies |

**Não encontrado (busca vazia no PubMed):** os artigos de 2018 que definem CIK1–4 e a filogenia de LRR-II em angiospermas. Sem eles não confrontei a nomenclatura CIK e as relações CIK1/CIK4 × CIK2/CIK3. Buscar por DOI antes de escrever.

## 4. Ressalvas que mudam a interpretação
1. **Raiz/grupo externo.** O grupo externo "SERK" é só de plantas com semente; o SERK de *Marchantia* (Mp7g09160) e dois de *Selaginella* ficam **fora** dele, em posição fraca (UFBoot 48–99 conforme o ramo). O enraizamento é plausível, mas a relação NIK/CIK × SERK × outras LRR-II **na base** não está resolvida. Incluir SERKs de briófitas/licófitas no grupo externo e testar raízes alternativas.
2. **Origem do clado NIK/CIK** não é datável: sem gimnospermas não dá para afirmar "específico de angiospermas" nem "de plantas com semente". Só vale "ausente em briófitas, licófita e samambaia nas espécies analisadas, com irmãs de ordem incerta".
3. **Ortologia sem reconciliação**: GeneRax e árvore de espécies não rodaram. As idades das duplicações vêm do padrão de cópias na árvore de genes, o que é bom para NIK3/4 e NIK5/6, mas NIK1/2 depende da linhagem mais frágil (item 5 acima).
4. **BUSCO 85%** tirou *Oryza* (84,9%) e *Solanum tuberosum*: a comparação com a corrida de 70% dirá se mudam as conclusões.
5. Confirmar em outra CPU (MCE) e conferir as referências citadas na aplicação final.
