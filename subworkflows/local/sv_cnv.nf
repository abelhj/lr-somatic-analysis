/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/


include { WAKHAN_HAPCORRECT                             } from '../../modules/local/WAKHAN_HAPCORRECT.nf'
include { HAPLOTAG                                      } from '../../modules/local/HAPLOTAG.nf'
include { DEEPSOMATIC_LUMOS                             } from '../../modules/local/DEEPSOMATIC_LUMOS.nf'
include { SEVERUS                                       } from '../../modules/local/SEVERUS.nf'
include { WAKHAN_CNA                                    } from '../../modules/local/WAKHAN_CNA.nf'
include { WAKHAN_CNA_new                                } from '../../modules/local/WAKHAN_CNA_new.nf'
include { ANNOTATE_VARIANTS                             } from '../../modules/local/ANNOTATE_VARIANTS.nf'
include { ANNOTATE_SOMATIC                              } from '../../modules/local/ANNOTATE_SOMATIC.nf'
include { FILTER_SMALL_VAR                              } from '../../modules/local/FILTER_SMALL_VAR.nf'
include { FILTER_SMALL_SOMATIC                          } from '../../modules/local/FILTER_SMALL_SOMATIC.nf'
include { SVPACK                                        } from '../../modules/local/SVPACK.nf'
include { ANNOTATE_SV_VEP                               } from '../../modules/local/ANNOTATE_SV_VEP.nf'
include { FILTER_SV                                     } from '../../modules/local/FILTER_SV.nf'
include { FILTER_CNV                                    } from '../../modules/local/FILTER_CNV.nf'


~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CREATE CHANNELS FOR INPUT PARAMETERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// FastA reference
ch_fasta_reference = params.fasta
    ? Channel.fromPath("${params.fasta}*", checkIfExists: true).collect()
    : Channel.empty()

// Vep cache
ch_vep_cache = params.vep_cache
    ? Channel.fromPath(params.vep_cache, checkIfExists: true).collect()
    : Channel.empty()

// Gene regions
ch_gene_regions = params.gene_regions
    ? Channel.fromPath("${params.gene_regions}*", checkIfExists: true).collect()
    : Channel.empty()

// SV regions
ch_sv_regions = params.sv_regions
    ? Channel.fromPath("${params.sv_regions}*", checkIfExists: true).collect()
    : Channel.empty()

// Cytobands
ch_cytobands = params.cytobands
    ? Channel.fromPath("${params.cytobands}*", checkIfExists: true).collect()
    : []

// Custom annotation VCF
ch_custom_annotation_vcf = params.custom_annotation_vcf
    ? Channel.fromPath("${params.custom_annotation_vcf}*", checkIfExists: true).collect()
    : []

// SV Insertion filter BED file
ch_sv_insertion_filter = params.sv_insertion_filter
    ? Channel.fromPath("${params.sv_insertion_filter}*", checkIfExists: true).collect()
    : []

// Chromoseq_hotspots
ch_hotspots = params.chromoseq_hotspots
    ? Channel.fromPath("${params.chromoseq_hotspots}*", checkIfExists: true).collect()
    : []

// Chromoseq_hotspots
ch_hotspots = params.chromoseq_hotspots
    ? Channel.fromPath("${params.chromoseq_hotspots}*", checkIfExists: true).collect()
    : []

ch_severus_pon = params.severus_pon
    ? Channel.fromPath("${params.severus_pon}*", checkIfExists: true).collect()
    : []

ch_trf = params.trf
    ? Channel.fromPath("${params.trf}*", checkIfExists: true).collect()
    : []

ch_genes_cnv = params.chromoseq_genes_cnv
    ? Channel.fromPath("${params.chromoseq_genes_cnv}*", checkIfExists: true).collect()
    : []

ch_recurrent_sv = params.chromoseq_recurrent_sv
    ? Channel.fromPath("${params.chromoseq_recurrent_sv}*", checkIfExists: true).collect()
    : []
  
ch_centromeres = params.centromeres
    ? Channel.fromPath("${params.centromeres}*", checkIfExists: true).collect()
    : []

// Report SV targets
ch_report_sv_targets = params.report_sv_targets
    ? Channel.fromPath(params.report_sv_targets, checkIfExists: true).collect()
    : Channel.empty()


/*
========================================================================================
    SUBWORKFLOW TO ANALYZE DATA
========================================================================================
*/

workflow SV_CNV {

    take:
    ch_input_files // channel: [ meta, path(dragen/*) ]

    main:
    ch_versions = Channel.empty()


//  ch_annotate_input = WAKHAN_HAPCORRECT.out.rephased_vcf.mix(WAKHAN_HAPCORRECT.out.rephased_vcf_tbi).groupTuple(size:2).map{ meta, files -> [ meta, files.flatten() ]}
//  //MODULE: ANNOTATE_VARIANTS
//  //
//    ANNOTATE_VARIANTS (
//      ch_input_files,
//      ch_fasta_reference,
//      ch_vep_cache,
//      ch_cytobands,
//      ch_custom_annotation_vcf
//    )
//
//
//    ANNOTATE_SOMATIC (
//      ch_input_files,
//      ch_fasta_reference,
//      ch_vep_cache,
//      ch_cytobands,
//      ch_custom_annotation_vcf
//   )
//   ch_versions = ch_versions.mix(ANNOTATE_VARIANTS.out.versions)
//
//
//   SEVERUS(
//     ch_input_files,
//     ch_fasta_reference,
//     ch_trf,
//     ch_severus_pon
//   )
//   ch_versions = ch_versions.mix(SEVERUS.out.versions)
//
//    WAKHAN_CNA_new(
//        //SEVERUS.out.severus_vcf,
//        ch_input_files,
//        ch_fasta_reference,
//        ch_genes_cnv
//      )
//   ch_versions = ch_versions.mix(WAKHAN_CNA_new.out.versions)
//
//
//   SVPACK(
//     ch_input_files
//   )
//   ch_versions = ch_versions.mix(SVPACK.out.versions)
//
//   ANNOTATE_SV_VEP(
//       ch_input_files,
//       ch_fasta_reference,
//       ch_vep_cache,
//       ch_cytobands,
//       ch_sv_regions
//    )

    ch_filter_input = SVPACK.out.vcf.mix(ANNOTATE_SV_VEP.out.vcf).groupTuple(size:2).map{ meta, files -> [ meta, files.flatten() ]}
    FILTER_SV(
       //ch_filter_input,
       ch_input_files,
       ch_sv_regions,
       ch_gene_regions,
       ch_recurrent_sv,
       ch_sv_insertion_filter
    )
    ch_versions = ch_versions.mix(FILTER_SV.out.versions)

    FILTER_CNV(
        //WAKHAN_CNA.out.wakhan_output,
        ch_input_files,
        ch_sv_regions,
        ch_gene_regions,
        ch_cytobands,
        ch_centromeres
    )
    ch_versions = ch_versions.mix(FILTER_CNV.out.versions)    



    emit:
    versions = ch_versions  // channel: [ path(file) ]

}