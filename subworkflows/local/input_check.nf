//
// Check input samplesheet and get read channels
//

include { SAMPLESHEET_CHECK } from '../../modules/local/samplesheet_check'

workflow INPUT_CHECK {
    take:
    samplesheet // file: /path/to/samplesheet.csv

    main:
    SAMPLESHEET_CHECK ( samplesheet )
        .csv
        .splitCsv ( header:true, sep:',' )
        .map { create_reads_channel(it) }
        .set { input_dir }

    emit:
    input_dir                                     // channel: [ val(meta), [ input_dir ] ]
    versions = SAMPLESHEET_CHECK.out.versions // channel: [ versions.yml ]
}

// Function to get list of [ meta, [ reads ] ]
def create_reads_channel(LinkedHashMap row) {
    // create meta map
    def meta = [:]
    meta.id         = row.id
    meta.sample         = row.sample
    meta.batch         = row.batch
    meta.kit         = row.kit
    meta.input_dir   = row.input_dir

    // add path(s) of the reads files to the meta map
    def dir_meta = []
        dir_meta = [ meta, row.input_dir ]
    return dir_meta
}
