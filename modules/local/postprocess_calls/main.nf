/*
 * PostprocessGermlineCNVCalls for one SG of a cohort, by its sample index, over the ploidy calls and every shard, as
 * cpg-flow-gcnv's postprocess_calls. Twice: POSTPROCESS_CALLS before joint segmentation, and RECALCULATE_QUALITY
 * after it, with the cohort's clustered breakpoints, the SG's intervals VCF from the first pass, and a QC status.
 */

// before joint segmentation: never published
process POSTPROCESS_CALLS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(ploidy_calls), path(shards, stageAs: 'shards/*')
    path dict
    val shard_names       // in interval_shards' order
    val allosomal_contigs

    output:
    tuple val(meta), path("${meta.id}.intervals.vcf.gz"), path("${meta.id}.intervals.vcf.gz.tbi"), path("${meta.id}.segments.vcf.gz"), path("${meta.id}.segments.vcf.gz.tbi"), path("${meta.id}.ratios.tsv")

    script:
    postprocess(meta, ploidy_calls, dict, shard_names, allosomal_contigs, task.memory, '')

    stub:
    """
    for name in intervals segments; do
        echo ${(shards instanceof List ? shards : [shards]).collect { shard -> shard.name }.toSorted().join(' ')} > ${meta.id}.\$name.vcf.gz
        touch ${meta.id}.\$name.vcf.gz.tbi
    done
    echo ${meta.index} > ${meta.id}.ratios.tsv
    """
}

// after joint segmentation: published to the cohort's sg/ directory
process RECALCULATE_QUALITY {
    tag "${meta.id}"

    input:
    tuple val(meta), path(intervals_vcf, stageAs: 'in/*'), path(intervals_tbi, stageAs: 'in/*'), path(clustered_vcf), path(clustered_tbi), path(ploidy_calls), path(shards, stageAs: 'shards/*')
    tuple path(fasta), path(fai), path(dict)
    val shard_names
    val allosomal_contigs
    val max_events
    val max_pass_events

    output:
    tuple val(meta), path("${meta.id}.intervals.vcf.gz"), path("${meta.id}.intervals.vcf.gz.tbi"), path("${meta.id}.segments.vcf.gz"), path("${meta.id}.segments.vcf.gz.tbi"), path("${meta.id}.ratios.tsv"), path("${meta.id}.qc_status.txt")

    script:
    def clustered = "--clustered-breakpoints ${clustered_vcf} --input-intervals-vcf ${intervals_vcf} -R ${fasta}"
    def segments = "${meta.id}.segments.vcf.gz"
    // Non-reference segments, and those of them that PASS. The counts start at 0, where cpg-flow-gcnv's were empty
    // for an SG without any, which failed the comparison and so gave that SG an EXCESSIVE status
    """
    ${postprocess(meta, ploidy_calls, dict, shard_names, allosomal_contigs, task.memory, clustered)}

    NUM_SEGMENTS=\$(zcat ${segments} | awk '!/^#/ && !/0\\/0/ && !/\t0:1:/ {count++} END {print count + 0}')
    NUM_PASS_SEGMENTS=\$(zcat ${segments} | awk '!/^#/ && !/0\\/0/ && !/\t0:1:/ && /PASS/ {count++} END {print count + 0}')
    if [ \$NUM_SEGMENTS -lt ${max_events} ]; then
        if [ \$NUM_PASS_SEGMENTS -lt ${max_pass_events} ]; then
            echo "PASS" > ${meta.id}.qc_status.txt
        else
            echo "EXCESSIVE_NUMBER_OF_PASS_EVENTS" > ${meta.id}.qc_status.txt
        fi
    else
        echo "EXCESSIVE_NUMBER_OF_EVENTS" > ${meta.id}.qc_status.txt
    fi
    cat ${meta.id}.qc_status.txt
    """

    stub:
    // a test config may give SGs other statuses
    def status = (task.ext.stub_qc_status ?: [:])[meta.id] ?: 'PASS'
    """
    for name in intervals segments; do
        echo ${clustered_vcf} ${intervals_vcf} > ${meta.id}.\$name.vcf.gz
        touch ${meta.id}.\$name.vcf.gz.tbi
    done
    echo ${meta.index} > ${meta.id}.ratios.tsv
    echo ${status} > ${meta.id}.qc_status.txt
    """
}

def postprocess(meta, ploidy_calls, dict, shard_names, allosomal_contigs, memory, extra) {
    def mib = ((memory.toBytes() - 1_000_000_000) / 1_048_576) as long
    def allosomal = allosomal_contigs.collect { contig -> "--allosomal-contig ${contig}" }.join(' ')
    def models = shard_names.collect { name -> "--model-shard-path inputs/${name}-model" }.join(' ')
    def calls = shard_names.collect { name -> "--calls-shard-path inputs/${name}-calls" }.join(' ')
    """
    mkdir inputs
    tar -xzf ${ploidy_calls} -C inputs
    for SHARD in ${shard_names.collect { name -> "shards/${name}.tar.gz" }.join(' ')}; do
        tar -xzf \$SHARD -C inputs
    done

    gatk --java-options "-Xms${mib}M -Xmx${mib}M" PostprocessGermlineCNVCalls \\
        --sequence-dictionary ${dict} ${allosomal} \\
        --contig-ploidy-calls inputs/ploidy-calls \\
        ${models} ${calls} \\
        --sample-index ${meta.index} \\
        --output-genotyped-intervals ${meta.id}.intervals.vcf.gz \\
        --output-genotyped-segments ${meta.id}.segments.vcf.gz \\
        --output-denoised-copy-ratios ${meta.id}.ratios.tsv ${extra}

    tabix -f ${meta.id}.intervals.vcf.gz
    tabix -f ${meta.id}.segments.vcf.gz
    """
}
