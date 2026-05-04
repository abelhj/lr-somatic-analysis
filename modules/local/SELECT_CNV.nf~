process FILTER_CNV {
    tag "filter_sv"
    label 'process_single'

    conda "conda-forge::python=3.8.3"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'ghcr.io/dhslab/docker-cleutils:240129' :
        'ghcr.io/dhslab/docker-cleutils:240129' }"

    input:
    tuple val(meta), path(vcfs)
    path(sv_bed)
    path(genes_bed)
    path(cytobands)
    path(centromeres)


    output:
    tuple val(meta), path("${meta.sample}*.filtered.txt"), emit: txt
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script: // This script is bundled with the pipeline, in nf-core/wgsnano/bin/
    """

    ploidy_rank=${meta.sample}.solutions_ranks.tsv 
    cna_output=${meta.sample}_wakhan_cna_out1


    python /storage2/fs1/dspencer/Active/spencerlab/abelhj/ont/wgsnano-analysis/bin/filter_cnv.py \
    --ploidy \$ploidy_rank \
    -i \$cna_output \
    --genebed $genes_bed --svgenebed $sv_bed \
    --outfile ${meta.sample}.cnv.filtered.txt --cb $cytobands \
    --min_cnv_size 10000 -c $centromeres


    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //g')
    END_VERSIONS
    """
}
