// Both stages share resources/usr/bin/clustering.py.
process CLUSTER_LABELS {
    tag "$meta.id"
    label 'process_medium'

    container 'docker.io/nfdata/sc_rnaseq:v1.0.1'

    input:
    tuple val(meta), path(input_h5mu)
    val resolution_min
    val resolution_max

    output:
    tuple val(meta), path("matrix.labels.h5mu"), emit: h5mu
    tuple val(meta), path("labels_metadata.csv"), emit: metadata_final
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # Use task-local caches: shared /tmp cache subdirectories may belong to another user.
    export NUMBA_CACHE_DIR="\$PWD/.cache/numba"
    export MPLCONFIGDIR="\$PWD/.cache/matplotlib"
    export XDG_CONFIG_HOME="\$PWD/.config"
    mkdir -p "\$NUMBA_CACHE_DIR" "\$MPLCONFIGDIR" "\$XDG_CONFIG_HOME"

    clustering.py -ad $input_h5mu -min_res $resolution_min -max_res $resolution_max --stage labels -o matrix.labels.h5mu -csv labels_metadata.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        clustering.py: \$(clustering.py --version 2> /dev/null | grep -v scanpy)
    END_VERSIONS
    """

    stub:
    """
    touch matrix.labels.h5mu labels_metadata.csv
    echo '\"${task.process}\": {}' > versions.yml
    """
}

process CLUSTERING  {
    tag "$meta.id"
    label 'process_medium'

    container 'docker.io/nfdata/sc_rnaseq:v1.0.1'

    input:
    tuple val(meta), path(input_h5mu)
    val resolution_min
    val resolution_max
    val top_n_markers

    output:
    tuple val(meta), path("matrix.clustered*.h5mu")   , emit: h5mu
    tuple val(meta), path("final_metadata.csv")       , emit: metadata_final
    path "cluster_id*.pdf"                            , emit: clusters
    path "ranked_genes.xlsx"                          , emit: ranked_genes
    path "top_*_markers_heatmap.pdf"                  , emit: heatmaps
    path "versions.yml"                               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # Use task-local caches: shared /tmp cache subdirectories may belong to another user.
    export NUMBA_CACHE_DIR="\$PWD/.cache/numba"
    export MPLCONFIGDIR="\$PWD/.cache/matplotlib"
    export XDG_CONFIG_HOME="\$PWD/.config"
    mkdir -p "\$NUMBA_CACHE_DIR" "\$MPLCONFIGDIR" "\$XDG_CONFIG_HOME"

    clustering.py -ad $input_h5mu -min_res $resolution_min -max_res $resolution_max -n $top_n_markers --stage reports

    cat <<-END_VERSIONS >> versions.yml
    "${task.process}":
        clustering.py: \$(clustering.py --version 2> /dev/null | grep -v scanpy)
    END_VERSIONS
    """

    stub:
    """
    touch matrix.clustered.h5mu
    touch final_metadata.csv
    touch cluster_id_all.pdf
    touch ranked_genes.xlsx top_${top_n_markers}_markers_heatmap.pdf

    echo '\"${task.process}\": {}' > versions.yml
    """


}
