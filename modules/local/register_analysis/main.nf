/*
 * Record one published file as a Metamist analysis of `type`, in meta.project, linked to cohorts or to SGs, with its
 * secondary files and analysis meta. Included as REGISTER_COHORT_VCF (linked to its cohort), REGISTER_MULTICOHORT
 * (linked to every cohort behind its cohort hash) and REGISTER_DATASET_VCF (linked to the dataset's SGs behind it).
 * The URIs come from main.nf, built from the same meta fields publishDir publishes with.
 */
process REGISTER_ANALYSIS {
    tag "${meta.id}"

    input:
    // secondary: [key: uri]; analysis_meta: [key: value]; links: [cohorts: [ids]] or [sgs: [ids]]. Each keeps its
    // order on the command line
    tuple val(meta), val(output), val(secondary), val(analysis_meta), val(links)
    val type
    val wait_minutes // how long to wait for every file to be published

    output:
    val meta

    script:
    def attempts = wait_minutes * 6
    def files = ([output] + secondary.values()).join(' ')
    def args = registrationArgs(meta, output, type, secondary, analysis_meta, links)
    """
    # publishDir copies asynchronously, so the outputs may not be in GCS yet
    for i in \$(seq ${attempts}); do
        python3 -c "import sys; from cpg_utils.existence_checks import exists_not_cached as e; sys.exit(not all(map(e, sys.argv[1:])))" \\
            ${files} && break
        sleep 10
    done

    # fails (listing them) if any file is still missing
    python3 -m cpg_utils.metamist_registration ${args}
    """

    stub:
    def args = registrationArgs(meta, output, type, secondary, analysis_meta, links)
    """
    echo python3 -m cpg_utils.metamist_registration --dry ${args}
    """
}

def registrationArgs(meta, output, type, secondary, analysis_meta, links) {
    // metamist_registration's --secondary takes one or more values, so it's left off when there are none
    def secondary_args = secondary ? "--secondary ${keyValues(secondary)} " : ''
    def link_args = links.collect { kind, ids -> "--${kind} ${ids.join(' ')}" }.join(' ')
    "--project ${meta.project} --output ${output} --type ${type} ${secondary_args}${link_args} --meta ${keyValues(analysis_meta)}"
}

// key=value arguments, each single-quoted for the shell: a value may be JSON. metamist_registration splits each on
// '=', so a value can't hold one
def keyValues(map) {
    map.collect { key, value -> "'${key}=${value}'" }.join(' ')
}
