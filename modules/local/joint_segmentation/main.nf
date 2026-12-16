/*
 * JointGermlineCNVSegmentation over segments VCFs, as cpg-flow-gcnv's joint_segment_vcfs, with the cohort's
 * inferred-sex pedigree and preprocessed intervals. Included as SEGMENT_BLOCK, for one block of a cohort larger than
 * num_samples_per_scatter_block, and as JOINT_SEGMENTATION, for a whole cohort's SGs or its blocks' results. Named
 * <name>.vcf.gz; never published.
 */
process JOINT_SEGMENTATION {
    tag "${meta.id} ${name}"

    input:
    // the VCFs in the order given: the cohort's SG order, or its blocks'
    tuple val(meta), val(name), path(vcfs, stageAs: 'vcfs/*'), path(indexes, stageAs: 'vcfs/*'), path(pedigree), path(intervals)
    tuple path(fasta), path(fai), path(dict)

    output:
    tuple val(meta), val(name), path("${name}.vcf.gz"), path("${name}.vcf.gz.tbi")

    script:
    def inputs = (vcfs instanceof List ? vcfs : [vcfs]).collect { vcf -> "-V ${vcf}" }.join(' ')
    """
    gatk --java-options "${javaMemory(task.memory)}" JointGermlineCNVSegmentation \\
        -R ${fasta} \\
        -O ${name}.vcf.gz \\
        ${inputs} \\
        --model-call-intervals ${intervals} \\
        -ped ${pedigree}
    """

    stub:
    // the -V arguments the script would pass, in order
    def inputs = (vcfs instanceof List ? vcfs : [vcfs]).collect { vcf -> "${vcf}" }
    """
    printf '%s\\n' ${inputs.join(' ')} > ${name}.vcf.gz
    touch ${name}.vcf.gz.tbi
    """
}

// cpg-flow's java_mem_options: the whole task's memory less 1 GB, in MiB, for both -Xms and -Xmx
def javaMemory(memory) {
    def mib = ((memory.toBytes() - 1_000_000_000) / 1_048_576) as long
    "-Xms${mib}M -Xmx${mib}M"
}
