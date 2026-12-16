/*
 * An aneuploid SG's segments VCF cut down to chr1-chr22, as cpg-flow-gcnv's TrimOffSexChromosomes: a mitigation for
 * gCNV's joint segmentation falsely detecting aneuploidies (https://github.com/broadinstitute/gatk/issues/8834).
 * Never published.
 */
process TRIM_SEX_CHROMOSOMES {
    tag "${meta.id}"

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.id}.segments.vcf.bgz"), path("${meta.id}.segments.vcf.bgz.tbi")

    script:
    def autosomes = (1..22).collect { n -> "chr${n}" }.join(' ')
    """
    bcftools view -W=tbi -Oz -o ${meta.id}.segments.vcf.bgz ${vcf} ${autosomes}
    """

    stub:
    """
    echo trimmed ${vcf} > ${meta.id}.segments.vcf.bgz
    touch ${meta.id}.segments.vcf.bgz.tbi
    """
}
