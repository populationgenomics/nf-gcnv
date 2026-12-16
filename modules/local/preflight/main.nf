/*
 * Fail the run before any work starts if a per-cohort or per-SG file it would publish already exists. publishDir's
 * overwrite: false would leave such a file in place silently, and registration would then record a file this run
 * didn't write. Read counts aren't checked: ones that exist are reused, not made again.
 * A task, not a function in main.nf, so that -resume skips it: once it has passed, Nextflow caches it, and a resumed
 * run doesn't trip over the files its own earlier attempt published. One that failed isn't cached, so it checks
 * again.
 * Runs natively in the Nextflow process (exec:), so it needs no container or VM.
 */
process PREFLIGHT {
    input:
    // the run's plan, held back until checked, and every URI it would publish for its cohorts to train
    tuple val(plan), val(outputs)

    output:
    val plan

    exec:
    // one listing per destination folder, not one lookup per file
    def existing = outputs
        .groupBy { uri -> uri.substring(0, uri.lastIndexOf('/')) }
        .collectMany { dir, uris ->
            def present = (file(dir).listFiles() ?: []).collect { path -> path.name }.toSet()
            uris.findAll { uri -> uri.substring(uri.lastIndexOf('/') + 1) in present }
        }
        .toSorted()
    if (existing) {
        def message = "${existing.size()} output(s) of cohorts to train already exist, and the cohorts have no " +
            "gcnv_cohort_vcf analysis. Register or delete them, then rerun:\n  ${existing.join('\n  ')}"
        log.error(message)
        error(message)
    }
    // Nextflow reuses a cached task only if its work dir exists. A native task writes nothing there, and on GCS a
    // directory with no objects in it doesn't exist, so without this marker -resume would check again
    task.workDir.resolve('preflight.passed').text = outputs.collect { uri -> "${uri}\n" }.join()
}
