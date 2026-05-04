process WAKHAN_CNA_new {
    label 'process_high'
    conda '/opt/conda/envs/bio'
  
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'abelhj/wakhan:0.4.0' :
        'abelhj/wakhan:0.4.0' }"

    input:
        tuple val(meta), path(input_files)
        tuple val(meta), path(vcf)
        path (reference_fasta)
        path (reference_fasta_index)
        path (cnv_genes)

    output:
        tuple val(meta), path("${meta.sample}*_wakhan_cna_out1")    , emit: wakhan_output
        tuple val(meta), path("${meta.sample}.solutions_ranks.tsv")               , emit: wakhan_solution_ranks
        path  ("versions.yml")                                     , emit: versions

    script:
    """

        cp -r ${meta.sample}/${meta.sample}.wakhan_out/* .

       echo ""

        python3 /opt/wakhan/Wakhan/wakhan.py  cna --threads ${task.cpus} \
        --reference ${reference_fasta}\
        --target-bam ${meta.sample}/${meta.sample}.haplotagged.bam \
        --tumor-phased-vcf ${meta.sample}/${meta.sample}.rephased.vcf.gz \
        --genome-name ${meta.sample} \
        --cancer-genes ${cnv_genes} \
        --use-sv-haplotypes \
        --out-dir-plots . \
        --bin-size 50000  \
        --breakpoints severus_somatic.vcf \
        --phaseblocks-enable \
        --contigs 'chr1-22,chrX' \
        --copynumbers-subclonal-enable \
        --loh-enable

        mkdir -p ${meta.sample}_wakhan_cna_out1
        find . -mindepth 1 -maxdepth 1 -type d ! -name "${meta.sample}_wakhan_cna_out1" -print0 | xargs -0 -I {} mv "{}" ${meta.sample}_wakhan_cna_out1/
        find . -maxdepth 1 -type f -name "*.html" -print0 | xargs -0 -I {} mv "{}" ${meta.sample}_wakhan_cna_out1/
         
        cp solutions_ranks.tsv ${meta.sample}.solutions_ranks.tsv
        cp solutions_ranks.tsv ${meta.sample}_wakhan_cna_out1/${meta.sample}.solutions_ranks.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        wakhan: wakhan:abelhj
    END_VERSIONS
    """

}
