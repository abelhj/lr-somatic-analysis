process ANNOTATE_SV {
    tag "${meta.sample}"
    label "process_low"

    container "ghcr.io/dhslab/docker-vep_release113:260310"

    input:
    tuple val(meta), path(vcf)
    path(reference_fasta)
    path(reference_fasta_index)
    path(vep_cache)
    path(cytobands)
    path(sv_bed)
    path(sv_insertion_filter)


    output:
    tuple val(meta), path("*.sv_vep.vcf.gz*"), emit: vcf
    path("versions.yml")                        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """

    distance=20000

    tabix -p bed $cytobands
    tabix -p bed $sv_bed
    tabix -p bed $sv_insertion_filter


   cat ${meta.sample}.severus.svpack.vcf | bgzip -c > ${meta.sample}.merged.vcf.gz

   tabix -p vcf ${meta.sample}.merged.vcf.gz


   bcftools view -i 'SVTYPE!="BND"' "${meta.sample}.merged.vcf.gz" \\
    | /opt/vep/src/ensembl-vep/vep \\
        --vcf \\
        --cache \\
        --symbol \\
        --term SO \\
        --offline \\
        --dir ${vep_cache} \\
        --distance 20000 \\
        --flag_pick \\
        --format vcf \\
        --dir_plugins /opt/lib/perl/VEP/Plugins/ \\
        --plugin TranscriptCoordinates,START,END \\
        --plugin CodingFrame,IntronFrame,ExonFrame \\
        --compress_output bgzip \\
        -o vep_cnvs_out.vcf.gz

    tabix -p vcf vep_cnvs_out.vcf.gz

    bcftools view -i 'SVTYPE=="BND"' "${meta.sample}.merged.vcf.gz" \\
    | /opt/vep/src/ensembl-vep/vep \\
        --vcf \\
        --cache \\
        --symbol \\
        --term SO \\
        --offline \\
        --dir ${vep_cache} \\
        --distance 20000 \\
        --flag_pick \\
        --format vcf \\
        --dir_plugins /opt/lib/perl/VEP/Plugins/ \\
        --plugin TranscriptCoordinates,START,END \\
        --plugin CodingFrame,IntronFrame,ExonFrame \\
        --compress_output bgzip \\
        -o vep_bnds_out.vcf.gz

    tabix -p vcf vep_bnds_out.vcf.gz

    bcftools concat -a vep_cnvs_out.vcf.gz vep_bnds_out.vcf.gz \\
    | bcftools sort \\
    | bcftools annotate -a ${sv_bed} \\
        -c CHROM,BEG,END,-,INFO/KnownSvGenes \\
        -H '##INFO=<ID=KnownSvGenes,Number=.,Type=String,Description="SV hotspot gene info:Type|Region|SYMBOL|Gene|Feature|START|END|STRAND.">' \\
        -l KnownSvGenes:append \\
    | bcftools annotate -a ${cytobands} \\
        -c CHROM,BEG,END,INFO/Cytobands,- \\
        -H '##INFO=<ID=Cytobands,Number=.,Type=String,Description="Cytobands">' \\
        -l Cytobands:append \\
    | bcftools annotate -a ${sv_insertion_filter} \\
        -c CHROM,BEG,END,INFO/SvInsertionHits,- \\
        -i 'INFO/SVTYPE="BND"' -k \\
        -H '##INFO=<ID=SvInsertionHits,Number=.,Type=String,Description="BND overlaps an known insertion.">' \\
        -Oz \\
        -o "${meta.sample}.sv_vep.vcf.gz"

    tabix -p vcf "${meta.sample}.sv_vep.vcf.gz"



    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vep: \$(/opt/vep/src/ensembl-vep/vep 2>&1 | grep ensembl-vep | awk -F ': ' '{print \$NF}')
    END_VERSIONS
    """

}