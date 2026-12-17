// ---------------- Etapa PHYLO: clado curado -> alinhamentos -> ML -> reconciliacao -> ortologos ----------------

process FINAL_PREP {
    publishDir "${params.outdir}/04_final_set", mode: 'copy'

    input:
    path members
    path report
    path queries
    path qdomains
    path excl

    output:
    path "members.faa", emit: members
    path "members_near.faa", emit: members_near
    path "roles.tsv", emit: roles
    path "og_far.txt", emit: og_far
    path "og_near.txt", emit: og_near

    script:
    """
    EXCL=""
    if [ -s ${excl} ]; then EXCL="--exclude ${excl}"; fi
    python3 ${projectDir}/bin/final_prep.py --members ${members} --report ${report} \\
        --queries ${queries} --queries-tsv ${qdomains} \$EXCL
    """
}

process ALIGN_LINSI {
    tag "${name}"
    label 'heavy'
    publishDir "${params.outdir}/04_final_set", mode: 'copy'

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path("${name}.mafft.aln.faa")

    script:
    """
    mafft --localpair --maxiterate 1000 --thread ${task.cpus} ${fasta} > ${name}.mafft.aln.faa
    """
}

process ALIGN_MUSCLE {
    tag "${name}"
    label 'heavy'
    publishDir "${params.outdir}/04_final_set", mode: 'copy'

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path("${name}.muscle.aln.faa")

    script:
    """
    muscle -super5 ${fasta} -output ${name}.muscle.aln.faa -threads ${task.cpus}
    """
}

process SPLIT_REGIONS {
    tag "${name}"
    publishDir "${params.outdir}/04_final_set", mode: 'copy'

    input:
    tuple val(name), path(aln)
    path qdomains

    output:
    tuple val(name), path("${name}.ecd.aln.faa"), path("${name}.kin.aln.faa"), emit: regions
    path "${name}.regions.tsv"

    script:
    """
    python3 ${projectDir}/bin/split_alignment.py --aln ${aln} --ref '${params.ref_label}' --domains ${qdomains}
    mv ecd.faa ${name}.ecd.aln.faa
    mv kin.faa ${name}.kin.aln.faa
    mv regions.tsv ${name}.regions.tsv
    """
}

// Matriz de referencia: ModelFinder completo (so aqui) + UFBoot2/SH-aLRT.
process IQTREE_MF {
    tag "${name}"
    label 'heavy'
    publishDir { "${params.outdir}/05_trees/${name}" }, mode: 'copy'

    input:
    tuple val(name), path(aln), path(og)

    output:
    tuple val(name), path("${name}.treefile"), path(aln), path(og), path("${name}.model.txt"), emit: res
    path "${name}.iqtree"
    path "${name}.log"
    path "${name}.contree"

    script:
    def madd = params.madd ? "-madd ${params.madd}" : ''
    """
    set -euo pipefail
    OG=\$(python3 ${projectDir}/bin/filter_og.py ${aln} ${og})
    ${params.iqtree_bin} -s ${aln} -m MFP -mset ${params.mset} --mrate ${params.mrate} --cmax ${params.cmax} ${madd} \\
        -B ${params.ufboot} --alrt ${params.alrt} --bnni -T ${task.cpus} -o "\$OG" --seed ${params.seed} --prefix ${name}
    awk -F': ' '/Best-fit model according to BIC/ {print \$2; exit}' ${name}.iqtree > ${name}.model.txt
    test -s ${name}.model.txt
    python3 ${projectDir}/bin/check_names.py ${aln} ${name}.treefile
    """
}

// Demais matrizes: reaproveitam o modelo da matriz de referencia (sem novo ModelFinder).
process IQTREE_FIXED {
    tag "${name}"
    label 'heavy'
    publishDir { "${params.outdir}/05_trees/${name}" }, mode: 'copy'

    input:
    tuple val(name), path(aln), path(og), path(model)

    output:
    tuple val(name), path("${name}.treefile"), path(aln), path(og), path(model), emit: res
    path "${name}.iqtree"
    path "${name}.log"
    path "${name}.contree"

    script:
    """
    set -euo pipefail
    OG=\$(python3 ${projectDir}/bin/filter_og.py ${aln} ${og})
    ${params.iqtree_bin} -s ${aln} -m \$(cat ${model}) -B ${params.ufboot} --alrt ${params.alrt} --bnni \\
        -T ${task.cpus} -o "\$OG" --seed ${params.seed} --prefix ${name}
    python3 ${projectDir}/bin/check_names.py ${aln} ${name}.treefile
    """
}

process IQTREE_FIXED_CLEAN {
    tag "${name}"
    label 'heavy'
    publishDir { "${params.outdir}/05_trees/${name}" }, mode: 'copy'

    input:
    tuple val(name), path(aln), path(og), path(model)

    output:
    tuple val(name), path("${name}.treefile"), path(aln), path(og), path(model), emit: res
    path "${name}.iqtree"
    path "${name}.log"
    path "${name}.contree"

    script:
    // So para matrizes com sequencias so-gap apos o ClipKIT (params.drop_empty): remove-as antes do IQ-TREE.
    """
    set -euo pipefail
    python3 ${projectDir}/bin/drop_empty.py ${aln} ${name}.clean.faa
    OG=\$(python3 ${projectDir}/bin/filter_og.py ${name}.clean.faa ${og})
    ${params.iqtree_bin} -s ${name}.clean.faa -m \$(cat ${model}) -B ${params.ufboot} --alrt ${params.alrt} --bnni \\
        -T ${task.cpus} -o "\$OG" --seed ${params.seed} --prefix ${name}
    python3 ${projectDir}/bin/check_names.py ${name}.clean.faa ${name}.treefile
    """
}

process IQTREE_BS {
    tag "${name}"
    cpus 4
    publishDir { "${params.outdir}/05_trees/${name}_stdboot" }, mode: 'copy'

    input:
    tuple val(name), path(tree), path(aln), path(og), path(model)

    output:
    path "${name}_bs.treefile"
    path "${name}_bs.contree"
    path "${name}_bs.iqtree"

    script:
    """
    set -euo pipefail
    ${params.iqtree_bin} -s ${aln} -m \$(cat ${model}) -b ${params.std_bootstrap} -T ${task.cpus} \\
        --seed ${params.seed} --prefix ${name}_bs
    """
}

process GENERAX {
    tag "${name}"
    cpus 2
    publishDir "${params.outdir}/06_reconciliation", mode: 'copy'

    input:
    tuple val(name), path(tree), path(aln), path(og), path(model)
    path species_tree

    output:
    tuple val(name), path("${name}.generax.nwk")

    script:
    """
    set -euo pipefail
    python3 - <<'PY'
import collections, re
m = collections.defaultdict(list)
for l in open("${aln}"):
    if l.startswith(">"):
        h = l[1:].strip(); m[h.split("|")[0]].append(h)
open("mapping.txt", "w").write("".join(f"{sp}:{';'.join(g)}\\n" for sp, g in m.items()))
t = open("${tree}").read()
open("start.nwk", "w").write(re.sub(r"[)][0-9.eE+/-]+:", "):", t))   # tira rotulos de suporte
open("families.txt", "w").write("[FAMILIES]\\n- ${name}\\nstarting_gene_tree = start.nwk\\nalignment = ${aln}\\nmapping = mapping.txt\\nsubst_model = ${params.generax_model}\\n")
PY
    ${params.generax_bin} -f families.txt -s ${species_tree} -p gx --rec-model UndatedDL --strategy SPR --max-spr-radius 5
    cp \$(find gx -name geneTree.newick | head -n 1) ${name}.generax.nwk
    python3 ${projectDir}/bin/check_names.py ${aln} ${name}.generax.nwk
    """
}

process CALL_ORTHOLOGS {
    tag "${label}"
    publishDir "${params.outdir}/07_orthologs", mode: 'copy'

    input:
    tuple val(label), path(tree), val(mode)
    path roles

    output:
    path "${label}_by_query.tsv"
    path "${label}_matrix.tsv"
    path "${label}_unassigned.tsv"
    path "${label}_role_changes.tsv"

    script:
    """
    python3 ${projectDir}/bin/call_orthologs.py --tree ${tree} --roles ${roles} --root-mode ${mode} --out ${label}
    """
}

process CONSTRAINED_ML {
    tag "${cname}"
    label 'heavy'

    input:
    tuple val(cname), path(constraint), path(aln), path(og), path(model)

    output:
    path "${cname}.treefile"

    script:
    """
    set -euo pipefail
    OG=\$(python3 ${projectDir}/bin/filter_og.py ${aln} ${og})
    ${params.iqtree_bin} -s ${aln} -m \$(cat ${model}) -g ${constraint} -T ${task.cpus} \\
        -o "\$OG" --seed ${params.seed} --prefix ${cname}
    """
}

process AU_TEST {
    label 'heavy'
    publishDir "${params.outdir}/08_topology_tests", mode: 'copy'

    input:
    tuple val(name), path(tree), path(aln), path(og), path(model)
    path constrained

    output:
    path "au.iqtree"

    script:
    """
    set -euo pipefail
    cat ${tree} ${constrained} > all.trees
    ${params.iqtree_bin} -s ${aln} -m \$(cat ${model}) -z all.trees -n 0 -zb 10000 -au -T ${task.cpus} --prefix au
    """
}
