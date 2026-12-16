/*
 * One shard of a cohort's GermlineCNVCaller, as cpg-flow-gcnv's GermlineCNV: COHORT mode over the filtered intervals
 * on the shard's contigs, with the ploidy calls. Its calls, model and tracking are tarred as <shard>.tar.gz. Never
 * published.
 */
process GERMLINE_CNV {
    tag "${meta.id} ${shard.name}"

    input:
    // shard: [name, contigs]
    tuple val(meta), val(shard), path(counts, stageAs: 'counts/*'), path(indexes, stageAs: 'counts/*'), path(annotated), path(filtered), path(ploidy_calls)

    output:
    tuple val(meta), val(shard), path("${shard.name}.tar.gz")

    script:
    def inputs = meta.sgs.collect { sg -> "--input counts/${sg}.counts.tsv.gz" }.join(' ')
    """
    tar -xzf ${ploidy_calls}

    awk '/^@/ || \$1 ~ /^(${shard.contigs.join('|')})\$/' < ${filtered} > job.shard.interval_list

    gatk \\
        --java-options "${javaMemory(task.memory)}" GermlineCNVCaller \\
        --run-mode COHORT --interval-merging-rule OVERLAPPING_ONLY \\
        --intervals job.shard.interval_list --annotated-intervals ${annotated} \\
        ${inputs} \\
        --contig-ploidy-calls ploidy-calls \\
        --output out --output-prefix ${shard.name}

    tar -czf ${shard.name}.tar.gz -C out ${shard.name}-calls ${shard.name}-model ${shard.name}-tracking
    """

    stub:
    """
    echo ${shard.contigs.join(' ')} > ${shard.name}.tar.gz
    """
}

// cpg-flow's java_mem_options: the whole task's memory less 1 GB, in MiB, for both -Xms and -Xmx
def javaMemory(memory) {
    def mib = ((memory.toBytes() - 1_000_000_000) / 1_048_576) as long
    "-Xms${mib}M -Xmx${mib}M"
}
