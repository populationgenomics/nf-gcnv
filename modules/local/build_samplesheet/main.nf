// cohorts -> the run's sheets: SGs to train, cohorts, datasets and the multi-cohort VCF; see bin/build_samplesheet.py
process BUILD_SAMPLESHEET {
    tag "${access_level}"

    input:
    val access_level
    val dataset          // the analysis dataset
    val cohorts
    val cohort_captures  // COHORT=capture pairs
    val aligned_ref_fasta // the reference of a CRAM whose analysis doesn't record one
    val counts_path      // an SG's read counts, with {dataset} and {sg_id} placeholders
    val multicohort_path // the multi-cohort VCF, with a {cohort_hash} placeholder
    val dataset_vcf_path // a dataset's CNV VCF, with {dataset} and {cohort_hash} placeholders
    val run_dir          // only read by publishDir (conf/base.config)

    output:
    tuple path('samplesheet.tsv'), path('cohorts.tsv'), path('datasets.tsv'), path('multicohort.tsv')

    script:
    """
    build_samplesheet.py \\
        --access-level ${access_level} \\
        --dataset ${dataset} \\
        --cohorts ${cohorts.join(' ')} \\
        --cohort-captures ${cohort_captures.collect { pair -> "'${pair}'" }.join(' ')} \\
        --aligned-ref-fasta '${aligned_ref_fasta}' \\
        --counts-path '${counts_path}' \\
        --multicohort-path '${multicohort_path}' \\
        --dataset-vcf-path '${dataset_vcf_path}'
    """

    stub:
    // stub runs have no Metamist, so a test config hands over a directory with the prepared files
    def prepared = task.ext.stub_samplesheet
    """
    cp ${prepared}/samplesheet.tsv ${prepared}/cohorts.tsv ${prepared}/datasets.tsv ${prepared}/multicohort.tsv .
    """
}
