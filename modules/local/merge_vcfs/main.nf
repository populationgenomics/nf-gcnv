/*
 * The three steps of a merge, as cpg-flow-gcnv's fast_merge_calls (subworkflows/local/merge_vcfs): bcftools merge
 * and norm, then bin/update_vcf_attributes.py, which needs Python and so another image, then bgzip and index.
 */

// the VCFs merged in the order given (a single VCF is passed through), then multiallelics split. With
// missing_to_ref, a missing call is merged as a reference call (-0)
process MERGE_VCFS {
    tag "${meta.id}"

    input:
    // each VCF and its index are staged into a folder of their own, as the multi-cohort merge's are all cohort.vcf.bgz
    tuple val(meta), path(vcfs, stageAs: 'vcfs/?/*'), path(indexes, stageAs: 'vcfs/?/*')
    val missing_to_ref

    output:
    tuple val(meta), path('split.vcf.gz')

    script:
    def inputs = vcfs instanceof List ? vcfs : [vcfs]
    def merge = inputs.size() == 1
        ? "ln -s ${inputs[0]} merged.vcf.gz"
        : "bcftools merge ${inputs.join(' ')} -Oz -o merged.vcf.gz --threads 4 -m all${missing_to_ref ? ' -0' : ''}"
    """
    ${merge}
    bcftools norm -m -any -Oz -o split.vcf.gz merged.vcf.gz
    """

    stub:
    def inputs = vcfs instanceof List ? vcfs : [vcfs]
    """
    echo merge${missing_to_ref ? ' -0' : ''} ${inputs.join(' ')} > split.vcf.gz
    """
}

// SVLEN, END and IDs, and reference-only rows dropped
process UPDATE_VCF_ATTRIBUTES {
    tag "${meta.id}"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path('updated.vcf.gz')

    script:
    """
    update_vcf_attributes.py ${vcf} updated.vcf.gz
    """

    stub:
    """
    cp ${vcf} updated.vcf.gz
    """
}

// <meta.vcfName>.vcf.bgz and its index, published to meta.vcfDir
process INDEX_VCF {
    tag "${meta.id}"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("${meta.vcfName}.vcf.bgz"), path("${meta.vcfName}.vcf.bgz.tbi")

    script:
    """
    bcftools view -W=tbi -Oz -o ${meta.vcfName}.vcf.bgz ${vcf}
    """

    stub:
    """
    cp ${vcf} ${meta.vcfName}.vcf.bgz
    touch ${meta.vcfName}.vcf.bgz.tbi
    """
}
