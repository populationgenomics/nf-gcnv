/*
 * Merge VCFs into one, as cpg-flow-gcnv's fast_merge_calls: bcftools merge -m all (passed through for a single VCF),
 * norm -m -any, update_vcf_attributes.py, then bgzip and index as <meta.vcfName>.vcf.bgz, published to meta.vcfDir.
 * Included as MERGE_COHORT, a cohort's SGs with missing calls as reference (every SG in a cohort shares a capture),
 * and as MERGE_MULTICOHORT, the cohort VCFs without (the cohorts' captures can differ).
 */

include { MERGE_VCFS ; UPDATE_VCF_ATTRIBUTES ; INDEX_VCF } from '../../../modules/local/merge_vcfs'

workflow MERGE {
    take:
    vcfs           // [meta, [VCFs], [their indexes]], in the order their samples are merged
    missing_to_ref // boolean: bcftools merge -0

    main:
    def merged = MERGE_VCFS(vcfs, missing_to_ref)
    def updated = UPDATE_VCF_ATTRIBUTES(merged)
    def indexed = INDEX_VCF(updated)

    emit:
    vcf = indexed // [meta, VCF, index]
}
