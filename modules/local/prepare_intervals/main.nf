/*
 * One capture's intervals for gCNV, as cpg-flow-gcnv's PrepareIntervals: PreprocessIntervals (padded, unbinned,
 * without the excluded contigs), then AnnotateIntervals, against the run reference. Once per distinct capture among
 * the cohorts to train; never published.
 */
process PREPARE_INTERVALS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(capture, stageAs: 'capture/*')
    tuple path(fasta), path(fai), path(dict)
    val exclude_intervals

    output:
    tuple val(meta), path('preprocessed.interval_list'), path('annotated_intervals.tsv')

    script:
    def exclude = exclude_intervals.collect { contig -> "--exclude-intervals ${contig}" }.join(' ')
    """
    gatk PreprocessIntervals \\
        --reference ${fasta} \\
        --intervals ${capture} \\
        ${exclude} \\
        --padding 250 \\
        --bin-length 0 \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --output preprocessed.interval_list

    gatk AnnotateIntervals \\
        --reference ${fasta} \\
        --intervals preprocessed.interval_list \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --output annotated_intervals.tsv
    """

    stub:
    """
    echo ${capture} > preprocessed.interval_list
    echo ${capture} > annotated_intervals.tsv
    """
}
