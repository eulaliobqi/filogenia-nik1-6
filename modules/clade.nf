// ---------------- Etapa CLADE: proteomas -> candidatos -> arvore ampla -> clado LRR-RLK II ----------------

process PREP_PROTEOME {
    tag "${species}"
    maxForks 2          // EBI recusa conexoes em rajada
    errorStrategy { task.attempt <= 4 ? 'retry' : 'terminate' }
    maxRetries 4
    publishDir "${params.outdir}/01_proteomes", mode: 'copy', pattern: '*.{stats.tsv,source.txt}'

    input:
    tuple val(species), val(group), val(proteome), val(regex), val(gene_map)

    output:
    tuple val(species), path("${species}.faa"), emit: faa
    path "${species}.stats.tsv", emit: stats
    path "${species}.source.txt"

    script:
    """
    set -euo pipefail
    case "${proteome}" in
      http://*|https://*|ftp://*) sleep \$(( ${task.attempt} * ${task.attempt} * 20 - 20 )); rm -f raw.dl; curl -fL --retry 5 --retry-delay 10 --retry-all-errors -o raw.dl "${proteome}" ;;
      *) cp "${proteome}" raw.dl ;;
    esac
    { echo "url_or_path\t${proteome}"; echo "date\t\$(date -u +%F)"; echo "sha256_download\t\$(sha256sum raw.dl | cut -d' ' -f1)"; } > ${species}.source.txt
    if gzip -t raw.dl 2>/dev/null; then mv raw.dl raw.dl.gz; gunzip raw.dl.gz; fi
    FT=""
    if [ -n "${gene_map}" ]; then
        curl -fL --retry 5 --retry-delay 10 --retry-all-errors -o ft.dl "${gene_map}"
        gunzip -c ft.dl > feature_table.txt
        FT="--feature-table feature_table.txt"
    fi
    python3 ${projectDir}/bin/longest_isoform.py --species "${species}" --regex '${regex}' \\
        --in raw.dl --out "${species}.faa" --stats "${species}.stats.tsv" --min-len ${params.min_len} \$FT
    rm -f raw.dl
    """
}

process BUSCO {
    tag "${species}"
    label 'heavy'

    input:
    tuple val(species), path(faa)

    output:
    path "short_summary.specific.*.${species}.txt", emit: summary

    script:
    """
    set -euo pipefail
    busco -i ${faa} -m proteins -l ${params.busco_lineage} -c ${task.cpus} -o ${species} -f \\
        --download_path ${params.busco_downloads}
    cp ${species}/short_summary.specific.*.${species}.txt .
    """
}

process BUSCO_SUMMARY {
    publishDir "${params.outdir}/01_proteomes", mode: 'copy'

    input:
    path summaries

    output:
    path "busco_summary.tsv", emit: table
    path "pass_species.txt", emit: pass

    script:
    """
    python3 ${projectDir}/bin/busco_summary.py --min-complete ${params.busco_min_complete} ${summaries}
    """
}

process BUILD_HMM {
    input:
    path queries

    output:
    path "lrr2.hmm"

    script:
    """
    set -euo pipefail
    seqkit grep -r -p '\\|(NIK|SERK)' ${queries} > lrr2_queries.faa
    mafft --auto --thread ${task.cpus} lrr2_queries.faa > lrr2_queries.aln
    hmmbuild --cpu ${task.cpus} -n lrr2 lrr2.hmm lrr2_queries.aln
    """
}

process SEARCH_DIAMOND {
    tag "${species}"

    input:
    tuple val(species), path(faa)
    path queries

    output:
    tuple val(species), path("${species}.diamond.ids")

    script:
    """
    set -euo pipefail
    diamond makedb --in ${faa} -d db --threads ${task.cpus} --quiet
    diamond blastp -d db -q ${queries} --ultra-sensitive -e ${params.evalue} --query-cover ${params.qcov} \\
        -k ${params.hits_per_query} --threads ${task.cpus} --outfmt 6 qseqid sseqid bitscore -o hits.tsv --quiet
    cut -f2 hits.tsv | sort -u > ${species}.diamond.ids
    """
}

process SEARCH_HMM {
    tag "${species}"

    input:
    tuple val(species), path(faa)
    path hmm

    output:
    tuple val(species), path("${species}.hmm.ids")

    script:
    """
    set -euo pipefail
    hmmsearch --cpu ${task.cpus} -E ${params.evalue} --tblout t.tbl -o /dev/null ${hmm} ${faa}
    awk '!/^#/' t.tbl | sort -k6,6gr | awk -v n=${params.hmm_top} 'NR<=n {print \$1}' | sort -u > ${species}.hmm.ids
    """
}

process MERGE_CANDIDATES {
    tag "${species}"

    input:
    tuple val(species), path(faa), path(dids), path(hids)

    output:
    path "${species}.cand.faa"

    script:
    """
    set -euo pipefail
    cat ${dids} ${hids} | sort -u > ids.txt
    seqkit grep -f ids.txt ${faa} > ${species}.cand.faa
    """
}

process BROAD_ALIGN {
    label 'heavy'

    input:
    path queries
    path qdomains
    path cands

    output:
    path "broad.aln.faa", emit: aln
    path "dedupe.map", emit: dedupe_map
    path "broad_all.faa", emit: all

    script:
    """
    set -euo pipefail
    python3 ${projectDir}/bin/dedupe_seqs.py broad_all.faa dedupe.map ${qdomains} ${queries} ${cands}
    mafft --auto --thread ${task.cpus} broad_all.faa > broad.aln.faa
    """
}

process TRIM {
    tag "${name}"

    input:
    tuple val(name), path(aln), val(mode)

    output:
    tuple val(name), path("${name}.trim.faa")

    script:
    """
    clipkit ${aln} -m ${mode} -o ${name}.trim.faa
    test -s ${name}.trim.faa
    """
}

process FASTTREE {
    label 'heavy'
    publishDir "${params.outdir}/02_broad_tree", mode: 'copy'

    input:
    tuple val(name), path(aln)

    output:
    path "broad.nwk"

    script:
    """
    FT=\$(command -v FastTree || command -v fasttree)
    \$FT -lg -gamma ${aln} > broad.nwk 2> fasttree.log
    """
}

process EXTRACT_CLADE {
    publishDir "${params.outdir}/03_clade", mode: 'copy'

    input:
    path tree
    path fasta
    path qdomains

    output:
    path "clade_members.faa", emit: members
    path "clade_report.tsv", emit: report
    path "clade_species_counts.tsv"
    path "clade_summary.txt"
    path "clade_rooted.nwk"

    script:
    """
    python3 ${projectDir}/bin/extract_clade.py --tree ${tree} --fasta ${fasta} --queries-tsv ${qdomains} \\
        --root-on ${params.root_on} --long-factor ${params.long_factor} --out clade
    """
}
