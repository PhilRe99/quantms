process RESOLVE_SILAC_CONFIG {
    label 'process_tiny'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/sdrf-pipelines:2.0.0--pyhdfd78af_0' :
        'biocontainers/sdrf-pipelines:2.0.0--pyhdfd78af_0' }"

    input:
    path openms_data, stageAs: 'openms.tsv'
    path experimental_design, stageAs: 'experimental_design.tsv'
    path sdrf, stageAs: 'input.sdrf.tsv'
    path chemistry_file, stageAs: 'input_chemistry.json'
    val fallback_variable_mods
    val allow_undeclared_labels

    output:
    path 'silac_config.json', emit: silac_config
    path 'silac_chemistry.json', emit: chemistry
    path 'versions.yml', emit: versions

    script:
    def fallbackMods = (fallback_variable_mods ?: '').replace("'", "'\"'\"'")
    def undeclaredArgs = allow_undeclared_labels == true ? '--allow-undeclared-labels' : ''

    """
    resolve_silac_config_experiment.py \\
        ${openms_data} \\
        ${experimental_design} \\
        ${sdrf} \\
        silac_config.json \\
        ${chemistry_file} \\
        --fallback-variable-mods '${fallbackMods}' ${undeclaredArgs}

    cp ${chemistry_file} silac_chemistry.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | cut -d ' ' -f 2)
    END_VERSIONS
    """
}
