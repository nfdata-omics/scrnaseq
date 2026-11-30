process CUSTOM_GENES {
    tag "${meta.id}_${custom_geneset.baseName}_${resolutions}"
    label 'process_medium'

    container = 'docker.io/nfdata/sc_rnaseq:v1.0.1'

    input:
    tuple val(meta), path(input_h5mu), path(custom_geneset), val(resolutions)

    output:
    path "*_features_plots.pdf"         , emit: feat_plot
    path "*_dotplot_r*.pdf"             , optional: true, emit: dotplot
    path "*_heatmap_r*.pdf"             , optional: true, emit: heatmap
    path "*_violin_r*.pdf"              , optional: true, emit: violin
    path "versions.yml"                 , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # Use task-local caches: shared /tmp cache subdirectories may belong to another user.
    export NUMBA_CACHE_DIR="\$PWD/.cache/numba"
    export MPLCONFIGDIR="\$PWD/.cache/matplotlib"
    export XDG_CONFIG_HOME="\$PWD/.config"
    mkdir -p "\$NUMBA_CACHE_DIR" "\$MPLCONFIGDIR" "\$XDG_CONFIG_HOME"

    custom_genes.py -ad "$input_h5mu" -g "$custom_geneset" -res "$resolutions"

    cat <<-END_VERSIONS >> versions.yml
    "${task.process}":
        custom_genes.py: \$(custom_genes.py --version 2> /dev/null | grep -v scanpy)
    END_VERSIONS
    """

    stub:
    def resolutionPlots = resolutions.toString().split(',')
        .findAll { it.trim().toDouble() != 100 }
        .collect { res ->
            def value = res.trim().toDouble()
            "touch ${custom_geneset.baseName}_dotplot_r${value}.pdf ${custom_geneset.baseName}_heatmap_r${value}.pdf ${custom_geneset.baseName}_violin_r${value}.pdf"
        }.join('\n')
    """
    touch "${custom_geneset.baseName}_features_plots.pdf"
    $resolutionPlots

    echo '\"${task.process}\": {}' > versions.yml
    """

}
