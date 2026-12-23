/*
========================================================================================
    IMPORT LOCAL MODULES/SUBWORKFLOWS
========================================================================================
*/

//
// MODULES: Local to the pipeline
//
include { MS1_LABELED_WORKFLOW } from '../modules/local/openms/ms1_labeled_workflow/main'

//
// SUBWORKFLOWS: Consisting of a mix of local and nf-core/modules
//
include { ID } from '../subworkflows/local/id/main'

/*
========================================================================================
    RUN MAIN WORKFLOW
========================================================================================
*/


workflow SILAC {
    take:
    ch_file_preparation_results
    ch_expected_runs
    ch_expdesign
    ch_database_wdecoy

    main:

    ch_software_versions = channel.empty()

    // Verify that every expected acquisition has a prepared mzML file.
    ch_prepared_by_id = ch_file_preparation_results
        .map { meta, mzml -> tuple(meta.mzml_id, meta, mzml) }

    ch_validated_runs = ch_expected_runs
        .map { meta, _spectra -> tuple(meta.mzml_id, meta.sdrf_filename) }
        .join(ch_prepared_by_id, failOnDuplicate: true, failOnMismatch: true)
        .map { run_id, filename, meta, mzml ->
            if (meta.sdrf_filename != filename) {
                error("SILAC acquisition metadata mismatch for '${run_id}'")
            }

            if (!mzml.toString().toLowerCase().endsWith('.mzml')) {
                error("SILAC requires mzML input after file preparation: ${mzml}")
            }

            tuple(meta, mzml)
        }

    //
    // SUBWORKFLOWS: ID
    //
    ID(ch_validated_runs, ch_database_wdecoy, ch_expdesign)
    ch_software_versions = ch_software_versions.mix(ID.out.versions)

    //
    // MODULE: MS1_LABELED_WORKFLOW
    //
    // Pair spectra and identifications by acquisition ID.
    ch_ids_by_run = ID.out.id_results
        .map { meta, ids -> tuple(meta.mzml_id, ids) }

    ch_silac_runs = ch_validated_runs
        .map { meta, mzml -> tuple(meta.mzml_id, meta.silac_labels, mzml) }
        .join(ch_ids_by_run, failOnDuplicate: true, failOnMismatch: true)

    // Sort complete run records before extracting the paired file lists.
    ch_quant_inputs = ch_silac_runs
        .toList()
        .filter { runs -> !runs.isEmpty() }
        .map { runs ->
            def chemistries = runs.collect { run -> run[1] }.unique()

            if (chemistries.size() != 1 || !chemistries[0]) {
                error("Expected one shared SILAC chemistry, found ${chemistries}")
            }

            def ordered = runs.sort { a, b -> a[0] <=> b[0] }

            tuple(
                chemistries[0],
                ordered.collect { run -> run[2] },
                ordered.collect { run -> run[3] }
            )
        }
        .combine(ch_expdesign)

    // Reuse the single search database for quantification.
    MS1_LABELED_WORKFLOW(ch_quant_inputs, ch_database_wdecoy.first())
    ch_software_versions = ch_software_versions.mix(MS1_LABELED_WORKFLOW.out.versions)

    emit:
    out_mztab        = MS1_LABELED_WORKFLOW.out.out_mztab
    out_consensusXML = MS1_LABELED_WORKFLOW.out.out_consensusXML
    versions         = ch_software_versions
}

/*
========================================================================================
    THE END
========================================================================================
*/
