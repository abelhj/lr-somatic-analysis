/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VALIDATE INPUTS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def summary_params = NfcoreSchema.paramsSummaryMap(workflow, params)

// Validate input parameters
WorkflowWgsnano.initialise(params, log)

// TODO nf-core: Add all file path parameters for the pipeline to the list below
// Check input path parameters to see if they exist
def checkPathParamList = [ params.input, params.multiqc_config, params.fasta ]
for (param in checkPathParamList) { if (param) { file(param, checkIfExists: true) } }

// Check mandatory parameters
if (params.input) { ch_input = file(params.input) } else { exit 1, 'Input samplesheet not specified!' }
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CONFIG FILES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

ch_multiqc_config          = Channel.fromPath("$projectDir/assets/multiqc_config.yml", checkIfExists: true)
ch_multiqc_custom_config   = params.multiqc_config ? Channel.fromPath( params.multiqc_config, checkIfExists: true ) : Channel.empty()
ch_multiqc_logo            = params.multiqc_logo   ? Channel.fromPath( params.multiqc_logo, checkIfExists: true ) : Channel.empty()
ch_multiqc_custom_methods_description = params.multiqc_methods_description ? file(params.multiqc_methods_description, checkIfExists: true) : file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// SUBWORKFLOW: Consisting of a mix of local and nf-core/modules
//
include { INPUT_CHECK } from '../subworkflows/local/input_check'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { SAMPLESHEET_CHECK                             } from '../modules/local/samplesheet_check.nf'
include { CUSTOM_DUMPSOFTWAREVERSIONS                   } from '../modules/nf-core/custom/dumpsoftwareversions/main'
include { MULTIQC                                       } from '../modules/local/MULTIQC'
include { WAKHAN_HAPCORRECT                             } from '../modules/local/WAKHAN_HAPCORRECT.nf'
include { HAPLOTAG                                      } from '../modules/local/HAPLOTAG.nf'
include { DEEPSOMATIC_LUMOS                             } from '../modules/local/DEEPSOMATIC_LUMOS.nf'
include { SEVERUS                                       } from '../modules/local/SEVERUS.nf'
include { WAKHAN_CNA                                    } from '../modules/local/WAKHAN_CNA.nf'
include { WAKHAN_CNA_new                                } from '../modules/local/WAKHAN_CNA_new.nf'
include { WAKHAN_CNA_v042                               } from '../modules/local/WAKHAN_CNA_v042.nf'
include { ANNOTATE_VARIANTS                             } from '../modules/local/ANNOTATE_VARIANTS.nf'
include { ANNOTATE_SOMATIC                              } from '../modules/local/ANNOTATE_SOMATIC.nf'
include { FILTER_SMALL_VAR                              } from '../modules/local/FILTER_SMALL_VAR.nf'
include { FILTER_SMALL_SOMATIC                          } from '../modules/local/FILTER_SMALL_SOMATIC.nf'
include { SVPACK                                        } from '../modules/local/SVPACK.nf'
//include { ANNOTATE_SV_VEP                               } from '../modules/local/ANNOTATE_SV_VEP.nf'
//include { FILTER_SV                                     } from '../modules/local/FILTER_SV.nf'
include { SELECT_CNV                                    } from '../modules/local/SELECT_CNV.nf'
include { ANNOTATE_CNV                                  } from '../modules/local/ANNOTATE_CNV.nf'
include { ANNOTATE_SV                                   } from '../modules/local/ANNOTATE_SV.nf'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    CREATE CHANNELS FOR INPUT PARAMETERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/



/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Info required for completion email and summary
def multiqc_report = []

workflow WGSNANO_ANALYSIS {

    ch_versions = Channel.empty()


     INPUT_CHECK (
         ch_input
     )
     ch_versions = ch_versions.mix(INPUT_CHECK.out.versions)
     ch_input_dir = INPUT_CHECK.out.input_dir.map{ meta, files -> [[sample: meta.sample], meta.input_dir] }.dump(tag: "ch_input_dir")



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
   SEVERUS(
       ch_input_dir,
       file(params.fasta),
       file(params.fasta_index),
       file(params.trf),
       file(params.severus_pon)
   )
   ch_versions = ch_versions.mix(SEVERUS.out.versions)

    WAKHAN_CNA_new(
        SEVERUS.out.severus_vcf,
        ch_input_dir,
        file(params.fasta),
        file(params.fasta_index),
        file(params.chromoseq_genes_cnv)
   )
   ch_versions = ch_versions.mix(WAKHAN_CNA_new.out.versions)

//    WAKHAN_CNA_v042(
//        SEVERUS.out.severus_vcf,
//        ch_input_dir,
//        file(params.fasta),
//        file(params.fasta_index),
//        file(params.chromoseq_genes_cnv),
//        file(params.centromeres)
//   )
//   ch_versions = ch_versions.mix(WAKHAN_CNA_v042.out.versions)


   SVPACK(
       SEVERUS.out.severus_output
   )
   ch_versions = ch_versions.mix(SVPACK.out.versions)


   ANNOTATE_SV(
       SVPACK.out.vcf,
       file(params.fasta),
       file(params.fasta_index),
       file(params.vep_cache),
       file(params.cytobands),
       file(params.sv_regions),
       file(params.sv_insertion_filter)
    )
    ch_versions = ch_versions.mix(ANNOTATE_SV.out.versions)

//   ANNOTATE_SV_VEP(
//       SVPACK.out.vcf,
//       file(params.fasta),
//       file(params.fasta_index),
//       file(params.vep_cache),
//       file(params.cytobands),
//       file(params.sv_regions)
//    )
//    ch_versions = ch_versions.mix(ANNOTATE_SV_VEP.out.versions)
//
//
//   ch_filter_input = SVPACK.out.vcf.mix(ANNOTATE_SV_VEP.out.vcf).groupTuple(size:2).map{ meta, files -> [ meta, files.flatten() ]}
//   FILTER_SV(
//      ch_filter_input,
//      file(params.sv_regions),
//      file(params.gene_regions),
//      file(params.chromoseq_recurrent_sv),
//      file(params.sv_insertion_filter)
//   )
//   ch_versions = ch_versions.mix(FILTER_SV.out.versions)
//
   ch_filter_cnv_input=WAKHAN_CNA_new.out.wakhan_solution_ranks.mix(WAKHAN_CNA_new.out.wakhan_output).groupTuple(size:2).map{ meta, files -> [ meta, files.flatten() ]}
   SELECT_CNV(
       ch_filter_cnv_input
   )


   ANNOTATE_CNV(
       SELECT_CNV.out.vcf,
       file(params.fasta),
       file(params.fasta_index),
       file(params.vep_cache),
       file(params.cytobands)
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    COMPLETION EMAIL AND SUMMARY
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow.onComplete {
    if (params.email || params.email_on_fail) {
        NfcoreTemplate.email(workflow, params, summary_params, projectDir, log, multiqc_report)
    }
    NfcoreTemplate.summary(workflow, params, log)
    if (params.hook_url) {
        NfcoreTemplate.IM_notification(workflow, params, summary_params, projectDir, log)
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
