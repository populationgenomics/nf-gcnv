/*
 * One SG's read counts over its cohort's preprocessed intervals, as cpg-flow-gcnv's CollectReadCounts, except that
 * the CRAM is decoded with the reference it was written against. Named <sg>.counts.tsv.gz, as GATK needs the whole
 * suffix to recognise the format, and published to the SG's own dataset for any later run to reuse.
 */
process COLLECT_READ_COUNTS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(cram), path(crai), path(fasta, stageAs: 'ref/*'), path(fai, stageAs: 'ref/*'), path(dict, stageAs: 'ref/*'), path(intervals)

    output:
    tuple val(meta), path("${meta.id}.counts.tsv.gz"), path("${meta.id}.counts.tsv.gz.tbi")

    script:
    """
    gatk --java-options "${javaMemory(task.memory)}" \\
        CollectReadCounts \\
        --reference ${fasta} \\
        --intervals ${intervals} \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --input ${cram} \\
        --read-index ${crai} \\
        --format TSV \\
        --output ${meta.id}.counts.tsv

    bgzip ${meta.id}.counts.tsv
    gatk IndexFeatureFile --input ${meta.id}.counts.tsv.gz
    """

    stub:
    """
    echo ${cram} ${fasta} > ${meta.id}.counts.tsv.gz
    touch ${meta.id}.counts.tsv.gz.tbi
    """
}

// cpg-flow's java_mem_options: the whole task's memory less 1 GB, in MiB, for both -Xms and -Xmx
def javaMemory(memory) {
    def mib = ((memory.toBytes() - 1_000_000_000) / 1_048_576) as long
    "-Xms${mib}M -Xmx${mib}M"
}
