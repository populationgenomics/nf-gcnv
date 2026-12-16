/*
 * One dataset's CNV VCF: its SGs taken from the multi-cohort VCF, keeping only sites where one of them has a
 * non-reference call (-c 1), where cpg-flow-gcnv's SplitAnnotatedCnvVcfByDataset kept every site. Published to the
 * dataset's own directory for the cohort hash.
 */
process SPLIT_BY_DATASET {
    tag "${meta.id}"

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path('dataset.vcf.bgz'), path('dataset.vcf.bgz.tbi')

    script:
    """
    printf '%s\\n' ${meta.sgs.join(' ')} > sgs.txt
    bcftools view \\
        ${vcf} \\
        --force-samples \\
        -S sgs.txt \\
        -c 1 \\
        -Oz \\
        -o dataset.vcf.bgz \\
        -W=tbi
    """

    stub:
    """
    echo bcftools view ${vcf} --force-samples -S ${meta.sgs.join(',')} -c 1 > dataset.vcf.bgz
    touch dataset.vcf.bgz.tbi
    """
}
