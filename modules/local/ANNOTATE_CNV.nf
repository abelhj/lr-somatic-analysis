process ANNOTATE_CNV {

    tag "${meta.sample}"
    label "process_low"

    container "ghcr.io/dhslab/docker-vep_release113:250810"

    input:
    tuple val(meta), path(vcf)
    path(reference_fasta)
    path(reference_fasta_index)
    path(vep_cache)
    path(cytobands)


    output:
    tuple val(meta), path("*.cnv_annotated.vcf.gz*"), emit: vcf
    path("versions.yml")                        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """

    cat ${meta.sample}.selected.wakhan_cna_subclonals.vcf \\
        | awk -v FS="\t" -v OFS="\t" '{ if(\$5=="<DEL>,<DUP>"){ \$5="<CNV>"; } print; }' \\
        | bgzip -c > vep_input.vcf.gz

    /opt/vep/src/ensembl-vep/vep \\
        --vcf \\
        --cache \\
        --offline \\
        -i vep_input.vcf.gz \\
        --format vcf \\
        --fields SYMBOL \\
        --dir $vep_cache \\
        --fasta $reference_fasta \\
        -o STDOUT \\
        --max_sv_size 300000000 \\
        --vcf_info_field VEPGENES \\
    | bcftools annotate \\
        -a $cytobands \\
        -c CHROM,BEG,END,INFO/Cytobands,- \\
        -H '##INFO=<ID=Cytobands,Number=.,Type=String,Description="Cytobands">' \\
        -l Cytobands:append \\
        | awk -v FS="\t" -v OFS="\t" '{ if(\$5=="<CNV>"){ \$5="<DEL>,<DUP>"; } print; }' \\
        | bgzip -c > "${meta.sample}.cnv_annotated.vcf.gz"

    tabix -p vcf "${meta.sample}.cnv_annotated.vcf.gz"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vep: \$(/opt/vep/src/ensembl-vep/vep 2>&1 | grep ensembl-vep | awk -F ': ' '{print \$NF}')
        bcftools: \$(bcftools --version | head -n 1 | cut -d ' ' -f 2)
    END_VERSIONS
    """
}