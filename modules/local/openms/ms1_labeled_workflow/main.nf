process MS1_LABELED_WORKFLOW {

    tag "${expdes.baseName}"
    label 'process_high'
    label 'openms'

    // Requires a newer OpenMS build with the extended SILAC quantification functionality.
    container "${ (workflow.containerEngine == 'singularity' || workflow.containerEngine == 'apptainer') && !task.ext.singularity_pull_docker_container ?
        'oras://ghcr.io/bigbio/openms-tools-thirdparty-sif:2026.12.03' :
        'ghcr.io/bigbio/openms-tools-thirdparty:2026.12.03' }"

    input:
    tuple val(labels), path(mzmls, arity: '1..*'), path(id_files, arity: '1..*'), path(expdes)
    path(fasta)

    output:
    path "${expdes.baseName}_openms.mzTab", emit: out_mztab
    path "${expdes.baseName}_openms.consensusXML", emit: out_consensusXML
    path "*.log", emit: log
    path "versions.yml", emit: versions

    script:
    def args = task.ext.args ?: ''

    // MS1LabeledWorkflow requires one identification file per spectra file.
    if (mzmls.size() != id_files.size()) {
        error "MS1_LABELED_WORKFLOW requires one identification file per spectra file"
    }

    // Preserve acquisition pairing because MS1LabeledWorkflow matches spectra and IDs by position.
    def mzmlArgs = mzmls.collect { item ->
        "'" + item.toString().replace("'", "'\"'\"'") + "'"
    }.join(' ')

    def idArgs = id_files.collect { item ->
        "'" + item.toString().replace("'", "'\"'\"'") + "'"
    }.join(' ')

    """
    MS1LabeledWorkflow \\
        -threads ${task.cpus} \\
        -in ${mzmlArgs} \\
        -ids ${idArgs} \\
        -labels "${labels}" \\
        -design "${expdes}" \\
        -fasta "${fasta}" \\
        -max_nr_labelled_aas ${params.silac_max_labelled_aas} \\
        -proteinFDR ${params.protein_level_fdr_cutoff} \\
        -picked_proteinFDR ${params.picked_fdr} \\
        -ProteinQuantification:fractions:aggregate ${params.silac_fraction_aggregation} \\
        -ratios:reference_channel ${params.silac_reference_channel} \\
        -ratios:min_ratio_count ${params.silac_min_ratio_count} \\
        -ratios:normalize ${params.silac_normalize_ratios} \\
        -targeted_quantification ${params.silac_targeted_quantification} \\
        -match_between_runs ${params.silac_match_between_runs} \\
        -out ${expdes.baseName}_openms.mzTab \\
        -out_cxml ${expdes.baseName}_openms.consensusXML \\
        $args \\
        2>&1 | tee ms1_labeled_workflow.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        MS1LabeledWorkflow: \$(MS1LabeledWorkflow 2>&1 | grep -E '^Version(.*)' | sed 's/Version: //g' | cut -d ' ' -f 1)
    END_VERSIONS
    """
}
