/*
 * A cohort's inferred-sex pedigree and aneuploid SGs, as cpg-flow-gcnv's UpgradePedWithInferred: its PED (from the
 * sample sheet) updated from the ploidy calls by bin/upgrade_ped_with_inferred_sex.py. The aneuploid SGs are those it
 * detects, plus any of the cohort's SGs in aneuploid_samples. Both files are published to the cohort's directory.
 */
process INFER_SEX_PEDIGREE {
    tag "${meta.id}"

    input:
    tuple val(meta), path(ploidy_calls)
    val aneuploid_samples // the run's whole list: only the cohort's own are kept

    output:
    tuple val(meta), path('inferred_sex.ped'), path('aneuploid_sgs.txt')

    script:
    def named = aneuploid_samples ? "--aneuploid ${aneuploid_samples.join(' ')}" : ''
    """
    printf '%s\\n' ${pedLines(meta.pedigree)} > cohort.ped
    tar -xzf ${ploidy_calls}
    upgrade_ped_with_inferred_sex.py cohort.ped inferred_sex.ped aneuploid_sgs.txt ploidy-calls ${named}
    """

    stub:
    // stub runs have no ploidy calls, so a test config names the SGs to treat as detected
    def detected = (task.ext.stub_aneuploid ?: []) + aneuploid_samples
    def aneuploid = meta.sgs.findAll { sg -> sg in detected }
    """
    printf '%s\\n' ${pedLines(meta.pedigree)} > inferred_sex.ped
    touch aneuploid_sgs.txt
    ${aneuploid ? "printf '%s\\n' ${aneuploid.join(' ')} > aneuploid_sgs.txt" : ''}
    """
}

// the PED's lines, each single-quoted for the shell: family, SG, father, mother, sex and phenotype, tab-separated
def pedLines(pedigree) {
    pedigree.collect { fields -> "'" + fields.join('\t').replace("'", "'\\''") + "'" }.join(' ')
}
