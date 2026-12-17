nextflow.enable.dsl = 2

include { PREP_PROTEOME ; BUSCO ; BUSCO_SUMMARY ; BUILD_HMM ; SEARCH_DIAMOND ; SEARCH_HMM ; MERGE_CANDIDATES ;
          BROAD_ALIGN ; TRIM ; FASTTREE ; EXTRACT_CLADE } from './modules/clade.nf'
include { FINAL_PREP ; ALIGN_LINSI ; ALIGN_MUSCLE ; SPLIT_REGIONS ; IQTREE_MF ; IQTREE_FIXED ; IQTREE_FIXED_CLEAN ; IQTREE_BS ; GENERAX ;
          CALL_ORTHOLOGS ; CONSTRAINED_ML ; AU_TEST } from './modules/phylo.nf'

// Etapa 1:  nextflow run main.nf --stage clade -profile server
// (curar results/03_clade/*; opcional: arquivo --exclude)
// Etapa 2:  nextflow run main.nf --stage phylo -profile server --clade_members ... --clade_report ...
// (o parser estrito do Nextflow 26.x nao aceita -entry)
workflow {
    if (params.stage == 'clade') {
        CLADE()
    } else if (params.stage == 'phylo') {
        PHYLO()
    } else {
        error "Use --stage clade (etapa 1) ou --stage phylo (etapa 2). Ver README.md"
    }
}

workflow CLADE {
    main:
    queries = file(params.queries, checkIfExists: true)
    qdomains = file(params.queries_domains, checkIfExists: true)

    species = channel.fromPath(params.species_csv, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            if (!row.proteome?.trim()) { error "species.csv: proteoma vazio para ${row.species}" }
            if (!row.gene_regex?.trim()) { error "species.csv: gene_regex vazio para ${row.species} (use 'none' ou uma regex)" }
            tuple(row.species.trim(), row.group, row.proteome.trim(), row.gene_regex.trim(), (row.gene_map ?: '').trim())
        }

    PREP_PROTEOME(species)

    if (params.busco) {
        BUSCO(PREP_PROTEOME.out.faa)
        BUSCO_SUMMARY(BUSCO.out.summary.collect())
        passed = BUSCO_SUMMARY.out.pass.splitText().map { sp -> tuple(sp.trim(), true) }
        proteomes = PREP_PROTEOME.out.faa.join(passed).map { sp, faa, flag -> tuple(sp, faa) }
    } else {
        proteomes = PREP_PROTEOME.out.faa
    }

    hmm = BUILD_HMM(queries)
    SEARCH_DIAMOND(proteomes, queries)
    SEARCH_HMM(proteomes, hmm)
    merged = proteomes.join(SEARCH_DIAMOND.out).join(SEARCH_HMM.out)
    MERGE_CANDIDATES(merged)

    BROAD_ALIGN(queries, qdomains, MERGE_CANDIDATES.out.collect())
    TRIM(BROAD_ALIGN.out.aln.map { f -> tuple('broad', f, params.broad_trim_mode) })
    FASTTREE(TRIM.out)
    EXTRACT_CLADE(FASTTREE.out, BROAD_ALIGN.out.all, qdomains)
}

workflow PHYLO {
    main:
    if (!params.clade_members || !params.clade_report) { error "Informe --clade_members e --clade_report" }
    queries = file(params.queries, checkIfExists: true)
    qdomains = file(params.queries_domains, checkIfExists: true)
    members = file(params.clade_members, checkIfExists: true)
    report = file(params.clade_report, checkIfExists: true)
    excl = params.exclude ? file(params.exclude, checkIfExists: true) : file("${projectDir}/assets/NO_EXCLUDE")

    FINAL_PREP(members, report, queries, qdomains, excl)

    // dois conjuntos: 'far' (com grupos externos distantes) e 'near' (so SERK/outros LRRII = anti-LBA)
    sets = FINAL_PREP.out.members.map { f -> tuple('far', f) }
        .mix(FINAL_PREP.out.members_near.map { f -> tuple('near', f) })
    ALIGN_LINSI(sets)
    if (params.muscle) {
        ALIGN_MUSCLE(sets)
        alns = ALIGN_LINSI.out.mix(ALIGN_MUSCLE.out)
    } else {
        alns = ALIGN_LINSI.out
    }
    // alns: (set, aln); o MUSCLE usa o mesmo nome de set -> distinguir pelo nome do arquivo
    aln_named = alns.map { set, f -> tuple(f.name.contains('muscle') ? "${set}_muscle".toString() : set, f) }
    SPLIT_REGIONS(aln_named, qdomains)

    // matrizes: full (trim e raw), ecd e quinase por conjunto
    regions = SPLIT_REGIONS.out.regions
    full_trim = aln_named.map { n, f -> tuple("full_${n}_trim".toString(), f, params.trim_mode) }
    // ECD so faz sentido sem os grupos externos distantes (LRR muito diferentes): nem aparar ecd_far*
    ecd_trim = regions.filter { n, e, k -> !n.startsWith('far') }.map { n, e, k -> tuple("ecd_${n}_trim".toString(), e, params.trim_mode) }
    kin_trim = regions.map { n, e, k -> tuple("kin_${n}_trim".toString(), k, params.trim_mode) }
    TRIM(full_trim.mix(ecd_trim, kin_trim))

    trimmed = TRIM.out
    raw = aln_named.filter { n, f -> n == 'far' }.map { n, f -> tuple('full_far_raw', f) }
    all_mats = trimmed.mix(raw)
        .combine(FINAL_PREP.out.og_far).combine(FINAL_PREP.out.og_near)
        .map { n, f, ofar, onear -> tuple(n, f, n.contains('near') ? onear : ofar) }
    // ModelFinder so na matriz de referencia; as demais reaproveitam o modelo escolhido
    ref_mat = all_mats.filter { n, f, og -> n == 'full_near_trim' }
    IQTREE_MF(ref_mat)
    ref = IQTREE_MF.out.res
    other_mats = all_mats.filter { n, f, og -> n != 'full_near_trim' }
        .combine(IQTREE_MF.out.res.map { n, t, a, o, m -> m })
    // matrizes com sequencias so-gap apos o ClipKIT (params.drop_empty) vao para um processo proprio
    // (processo separado para nao invalidar o cache das demais: o Nextflow inclui o texto-fonte do processo no hash)
    drop_names = (params.drop_empty ?: '').tokenize(',')
    IQTREE_FIXED(other_mats.filter { n, f, og, m -> !(n in drop_names) })
    IQTREE_FIXED_CLEAN(other_mats.filter { n, f, og, m -> n in drop_names })
    if ((params.std_bootstrap as int) > 0) { IQTREE_BS(ref) }   // `as int`: --std_bootstrap 0 chega como texto e `"0" > 0` passava

    orth_iq = ref.map { n, tree, aln, og, model -> tuple('iqtree', tree, 'serk') }
    if (params.species_tree) {
        sp_tree = file(params.species_tree, checkIfExists: true)
        GENERAX(ref, sp_tree)
        orth_gx = GENERAX.out.map { n, t -> tuple('generax', t, 'given') }
    } else {
        orth_gx = channel.empty()
    }
    CALL_ORTHOLOGS(orth_iq.mix(orth_gx), FINAL_PREP.out.roles)

    if (params.constraints_dir) {
        cons = channel.fromPath("${params.constraints_dir}/*.nwk", checkIfExists: true)
            .map { c -> tuple(c.baseName, c) }
            .combine(ref.map { n, tree, aln, og, model -> tuple(aln, og, model) })
            .map { cn, c, aln, og, model -> tuple(cn, c, aln, og, model) }
        CONSTRAINED_ML(cons)
        AU_TEST(ref, CONSTRAINED_ML.out.collect())
    }
}
