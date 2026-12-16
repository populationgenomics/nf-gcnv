/*
 * A cohort's intervals filtered on its read counts, and its contig ploidy calls and model, as cpg-flow-gcnv's
 * DeterminePloidy: FilterIntervals, then DetermineGermlineContigPloidy. The read counts are given in the cohort's
 * sorted SG order, which is each SG's sample index from here on. Never published.
 */
process DETERMINE_PLOIDY {
    tag "${meta.id}"

    input:
    // each SG's <sg>.counts.tsv.gz and its .tbi
    tuple val(meta), path(counts, stageAs: 'counts/*'), path(indexes, stageAs: 'counts/*'), path(preprocessed), path(annotated)
    path ploidy_priors

    output:
    tuple val(meta), path('filtered.interval_list'), path('ploidy-calls.tar.gz'), path('ploidy-model.tar.gz')

    script:
    def inputs = countsInputs(meta.sgs)
    """
    gatk --java-options "${javaMemory(task.memory)}" FilterIntervals \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --intervals ${preprocessed} --annotated-intervals ${annotated} \\
        ${inputs} \\
        --output filtered.interval_list

    gatk \\
        --java-options "${javaMemory(task.memory)}" \\
        DetermineGermlineContigPloidy \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --intervals filtered.interval_list \\
        --contig-ploidy-priors ${ploidy_priors} \\
        ${inputs} \\
        --output ploidy \\
        --output-prefix ploidy

    tar -czf ploidy-calls.tar.gz -C ploidy ploidy-calls
    tar -czf ploidy-model.tar.gz -C ploidy ploidy-model
    """

    stub:
    """
    echo ${countsInputs(meta.sgs)} > filtered.interval_list
    touch ploidy-calls.tar.gz ploidy-model.tar.gz
    """
}

// --input for each SG's counts, in the given (sorted) order, whatever order Nextflow staged them in
def countsInputs(sgs) {
    sgs.collect { sg -> "--input counts/${sg}.counts.tsv.gz" }.join(' ')
}

// cpg-flow's java_mem_options: the whole task's memory less 1 GB, in MiB, for both -Xms and -Xmx
def javaMemory(memory) {
    def mib = ((memory.toBytes() - 1_000_000_000) / 1_048_576) as long
    "-Xms${mib}M -Xmx${mib}M"
}
