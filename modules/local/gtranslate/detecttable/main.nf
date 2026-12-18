process GTRANSLATE_DETECTTABLE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "quay.io/microbiome-informatics/gtranslate@sha256:0382a3b9aa9b021c6b96ade69b42b0921ee87e978e367c056ebb228640d723f7"
   
    input:
    tuple val(meta), path(fastas, stageAs: "batch_input/*")
    path model_dir

    output:
    tuple val(meta), path("results/${meta.id}.translation_table_summary.tsv"), emit: translation_table_summary
    // Genomes gTranslate skipped, with the reason; empty if none
    tuple val(meta), path("results/predict/${meta.id}.failed_genomes.tsv")    , emit: failed_genomes
    tuple val("${task.process}"), val('gtranslate'), eval("gtranslate --version | sed -E 's/.*version ([0-9.]+).*/\\1/'"), emit: versions_gtranslate, topic: versions

    script:
    def args = task.ext.args ?: ''
    """
    for f in batch_input/*; do
        acc=\$(basename "\$f" | sed -E 's/\\.fasta\\.gz\$//')
        printf "%s\\t%s\\n" "\$f" "\$acc"
    done > batchfile.tsv

    GTRANSLATE_MODEL_PATH=${model_dir} gtranslate detect_table \\
        --batchfile batchfile.tsv \\
        --out_dir results \\
        --cpus ${task.cpus} \\
        --prefix ${meta.id} \\
        ${args}
    """

    stub:
    """
    mkdir -p results/predict
    touch results/${meta.id}.translation_table_summary.tsv
    touch results/predict/${meta.id}.failed_genomes.tsv
    """
}
