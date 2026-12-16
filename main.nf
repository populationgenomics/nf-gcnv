/*
 * Germline CNVs with GATK-gCNV for the exome SGs of Metamist cohorts: cohorts -> sample sheet -> each cohort without
 * a registered cohort VCF trained as one gCNV model, jointly segmented and merged into a cohort VCF, published to and
 * registered in the cohort's own project. Then, once every cohort has a cohort VCF, made or reused: a multi-cohort VCF
 * for the run's cohort hash, in the analysis dataset (params.dataset), and from it a dataset CNV VCF per dataset,
 * each unless already registered. See docs/DESIGN.md.
 */

include { BUILD_SAMPLESHEET } from './modules/local/build_samplesheet'
include { PREFLIGHT } from './modules/local/preflight'
include { SPLIT_BY_DATASET } from './modules/local/split_by_dataset'
include { REGISTER_ANALYSIS as REGISTER_COHORT_VCF } from './modules/local/register_analysis'
include { REGISTER_ANALYSIS as REGISTER_MULTICOHORT } from './modules/local/register_analysis'
include { REGISTER_ANALYSIS as REGISTER_DATASET_VCF } from './modules/local/register_analysis'
include { GCNV } from './subworkflows/local/gcnv'
include { MERGE as MERGE_MULTICOHORT } from './subworkflows/local/merge_vcfs'

/*
 * Types only: the defaults are in nextflow.config, which conf/base.config reads before this script is parsed.
 * Nextflow converts command-line values to these types, and fails the run if a param without `?` has no value.
 * cohorts and aneuploid_samples are Objects, read by idList(): a comma-separated String on the command line, or a
 * list from a params or config file.
 */
params {
    dataset: String
    cohorts: Object
    cohort_captures: Object
    accessLevel: String
    arGuid: String
    register: Boolean
    register_wait_minutes: Integer
    output_root: String?

    ref_fasta: String
    aligned_ref_fasta: String
    contig_ploidy_priors: String

    exclude_intervals: Object
    interval_shards: Object
    allosomal_contigs: Object
    num_samples_per_scatter_block: Integer
    gcnv_max_events: Integer
    gcnv_max_pass_events: Integer
    aneuploid_samples: Object

    gatk_gcnv_container: String
    bcftools_container: String
    cpg_container: String
}

/*
 * Output destinations. Each cohort's, SG's and dataset's are worked out here and carried in its meta: publishDir
 * (conf/base.config), the pre-flight check and registration all read them from there, so they can't drift apart.
 * The sample sheet builder gets the paths it checks as templates, for the same reason. Everything is under exome/,
 * as cpg-flow-gcnv's was.
 */
def metamistProject(ds) {
    params.accessLevel == 'test' ? "${ds}-test" : ds
}

// a dataset's main bucket, or <output_root>/<ds> for local runs
def bucket(ds) {
    params.output_root
        ? uriOf(file(params.output_root).resolve(ds))
        : "gs://cpg-${ds}-${params.accessLevel == 'test' ? 'test' : 'main'}"
}

def gcnvDir(ds) {
    "${bucket(ds)}/exome/gcnv"
}

// per-run records, in the analysis dataset: the run's sheets
def runDir() {
    "${bucket(params.dataset)}/gcnv_samplesheets/${params.arGuid}"
}

// an SG's read counts, in its own dataset, where cpg-flow-gcnv wrote them
def countsPath(ds, sg_id) {
    "${gcnvDir(ds)}/${sg_id}.counts.tsv.gz"
}

def multicohortPath(cohort_hash) {
    "${gcnvDir(params.dataset)}/multicohort/${cohort_hash}.vcf.bgz"
}

def datasetVcfPath(ds, cohort_hash) {
    "${gcnvDir(ds)}/${cohort_hash}/dataset.vcf.bgz"
}

// gs://bucket/path for cloud paths (Path.toString() drops the scheme), a plain path locally. No trailing slash
def uriOf(path) {
    (path.scheme == 'file' ? path.toString() : path.toUriString()).replaceAll('/+$', '')
}

// a list from a params or config file, or a comma/space separated string from the command line
def idList(param) {
    def ids = (param instanceof List) ? param : param.toString().tokenize(', ')
    ids.collect { id -> id.toString().trim() }.findAll { id -> id }
}

// the .dict beside a FASTA, where GATK looks for it. null for a FASTA without a FASTA extension
def refDict(fasta) {
    def dict = fasta.replaceFirst(/\.(fasta|fa|fna)(\.gz)?$/, '.dict')
    dict == fasta ? null : dict
}

// the GermlineCNVCaller shards, named as cpg-flow-gcnv's shard_items: ['chr1', 'chr2'] is part1c2
def shards() {
    params.interval_shards.collect { contigs ->
        [name: 'part' + contigs.collect { contig -> contig.toString().replaceFirst('^chr', '') }.join('c'), contigs: contigs.collect { contig -> contig.toString() }]
    }
}

// what the params block can't check: allowed values and shapes
def validateParams() {
    if (!(params.accessLevel in ['full', 'standard', 'test'])) {
        error("--accessLevel must be full, standard or test, got '${params.accessLevel}'")
    }
    if (!idList(params.cohorts)) {
        error('--cohorts must name at least one cohort')
    }
    if (!(params.cohort_captures instanceof Map)) {
        error('--cohort_captures must be a map of cohort ID to capture interval list, set in a config or params file')
    }
    def uncaptured = idList(params.cohorts).findAll { cohort -> !params.cohort_captures[cohort] }
    if (uncaptured) {
        error("--cohort_captures has no capture for ${uncaptured.join(', ')}")
    }
    def lists = [exclude_intervals: params.exclude_intervals, allosomal_contigs: params.allosomal_contigs]
    lists.each { name, value ->
        if (!(value instanceof List)) {
            error("--${name} must be a list of contigs, set in a config or params file")
        }
    }
    if (!(params.interval_shards instanceof List) || !params.interval_shards || !params.interval_shards.every { shard -> shard instanceof List && shard }) {
        error('--interval_shards must be a list of lists of contigs, set in a config or params file')
    }
    if (params.num_samples_per_scatter_block < 1) {
        error("--num_samples_per_scatter_block must be at least 1, got ${params.num_samples_per_scatter_block}")
    }
    if (!refDict(params.ref_fasta)) {
        error("--ref_fasta must end .fasta, .fa or .fna, so that GATK finds its .dict: ${params.ref_fasta}")
    }
}

/*
 * Fail before the sample sheet is built if this arGuid's run records already exist: publishDir would keep the
 * old ones silently. A resumed run finds its own records there, so -resume skips the check.
 */
def checkNoRunRecords() {
    if (workflow.resume) {
        return
    }
    def sheet = "${runDir()}/samplesheet.tsv"
    if (file(sheet).exists()) {
        error("Run records for arGuid ${params.arGuid} already exist. Launch with a new --arGuid:\n  ${sheet}")
    }
}

/*
 * A cohorts.tsv row -> the cohort's meta: its destinations and, to train, its SGs and pedigree (from the sample
 * sheet rows), or, done, its registered VCF.
 */
def parseCohort(c, rows) {
    if (!(c.kind in ['train', 'done'])) {
        fail("Unknown kind '${c.kind}' for ${c.cohort_id}, expected train or done")
    }
    if (!c.cohort_project || !c.capture) {
        fail("${c.cohort_id}: a cohort row needs cohort_project and capture")
    }
    def ds = c.cohort_project
    def dir = "${gcnvDir(ds)}/${c.cohort_id}".toString()
    def meta = [
        id: c.cohort_id,
        kind: c.kind,
        dataset: ds,
        project: metamistProject(ds),
        capture: c.capture,
        sg_count: c.sg_count as int,
        dir: dir,
        sgDir: "${dir}/sg".toString(),
        vcfDir: dir,
        vcfName: 'cohort',
    ]
    if (c.kind == 'done') {
        if (!c.cohort_vcf) {
            fail("${c.cohort_id}: a done cohort's row needs cohort_vcf")
        }
        return meta + [vcf: c.cohort_vcf]
    }
    def sgs = rows.findAll { row -> row.cohort_id == c.cohort_id }.toSorted { row -> row.sg_id }
    if (sgs.size() != meta.sg_count) {
        fail("${c.cohort_id}: the sample sheet has ${sgs.size()} SGs for it, but cohorts.tsv says ${meta.sg_count}")
    }
    meta + [
        vcf: "${dir}/cohort.vcf.bgz".toString(),
        sgs: sgs.collect { row -> row.sg_id },
        pedigree: sgs.collect { row -> [row.family, row.sg_id, row.father, row.mother, row.sex, row.phenotype] },
    ]
}

/*
 * A sample sheet row -> the SG's meta: its cohort, its place in the cohort's sorted SGs (its sample index), its CRAM
 * and the reference that decodes it, and its read counts, existing or to be made.
 */
def parseRow(r, cohort) {
    if (!cohort || cohort.kind != 'train') {
        fail("${r.sg_id}: its cohort ${r.cohort_id} isn't a cohort to train in cohorts.tsv")
    }
    if (!r.dataset) {
        fail("${r.sg_id}: a row needs dataset, the dataset the SG belongs to")
    }
    // a CRAM decodes only against the reference it was written with. The sample sheet builder fills it in for a
    // CRAM whose analysis doesn't record one
    if (!r.cram || !r.cram_ref) {
        fail("${r.sg_id}: a row needs cram, and cram_ref, the reference the CRAM was written against")
    }
    def dict = refDict(r.cram_ref)
    if (!dict) {
        fail("${r.sg_id}: can't read a CRAM written against ${r.cram_ref}, as GATK needs the .dict beside a .fasta, .fa or .fna")
    }
    if (!(r.counts_exist in ['true', 'false'])) {
        fail("${r.sg_id}: counts_exist must be true or false, got '${r.counts_exist}'")
    }
    [
        id: r.sg_id,
        dataset: r.dataset,
        cohort_id: cohort.id,
        cohort_dataset: cohort.dataset,
        cohort_size: cohort.sg_count,
        capture: cohort.capture,
        index: cohort.sgs.indexOf(r.sg_id),
        sgDir: cohort.sgDir,
        cram: r.cram,
        cram_ref: r.cram_ref,
        cram_dict: dict,
        counts_exist: r.counts_exist == 'true',
        counts: countsPath(r.dataset, r.sg_id).toString(),
        countsDir: gcnvDir(r.dataset).toString(),
    ]
}

// a datasets.tsv row -> the dataset's plan: its SGs behind the cohort hash, whether its CNV VCF is to be made, and where
def datasetPlan(d, cohort_hash) {
    def ds = d.dataset
    def vcf = datasetVcfPath(ds, cohort_hash).toString()
    [
        id: ds,
        dataset: ds,
        project: metamistProject(ds),
        cohort_hash: cohort_hash,
        sgs: d.sg_ids.tokenize(','),
        make: d.registered != 'true',
        vcf: vcf,
        dir: vcf.substring(0, vcf.lastIndexOf('/')),
    ]
}

// the multicohort.tsv row -> the multi-cohort VCF's plan: its cohorts, whether it's to be made, and where it is
def multicohortPlan(m) {
    def vcf = m.registered == 'true' ? m.vcf : multicohortPath(m.cohort_hash).toString()
    [
        id: m.cohort_hash,
        dataset: params.dataset,
        project: metamistProject(params.dataset),
        cohort_hash: m.cohort_hash,
        cohorts: m.cohorts.tokenize(','),
        make: m.registered != 'true',
        vcf: vcf,
        vcfDir: vcf.substring(0, vcf.lastIndexOf('/')),
        vcfName: m.cohort_hash,
    ]
}

// the run's sheets -> its plan: [cohorts, sgs, datasets, multicohort], checked against each other
def readSheet(samplesheet, cohorts_tsv, datasets_tsv, multicohort_tsv) {
    def rows = samplesheet.splitCsv(header: true, sep: '\t')
    def cohorts = cohorts_tsv.splitCsv(header: true, sep: '\t').collect { c -> parseCohort(c, rows) }
    def by_id = cohorts.collectEntries { cohort -> [cohort.id, cohort] }
    def sgs = rows.collect { r -> parseRow(r, by_id[r.cohort_id]) }
    def multicohort_rows = multicohort_tsv.splitCsv(header: true, sep: '\t')
    if (multicohort_rows.size() != 1) {
        fail("multicohort.tsv must have one row, got ${multicohort_rows.size()}")
    }
    def multicohort = multicohortPlan(multicohort_rows[0])
    if (multicohort.cohorts.toSorted() != cohorts.collect { cohort -> cohort.id }.toSorted()) {
        fail("multicohort.tsv's cohorts ${multicohort.cohorts} aren't cohorts.tsv's ${cohorts.collect { cohort -> cohort.id }}")
    }
    def datasets = datasets_tsv.splitCsv(header: true, sep: '\t').collect { d -> datasetPlan(d, multicohort.cohort_hash) }
    def unplanned = sgs.collect { sg -> sg.dataset }.unique() - datasets.collect { plan -> plan.dataset }
    if (unplanned) {
        fail("datasets.tsv must have a row for each SG's dataset: missing ${unplanned}")
    }
    [cohorts: cohorts, sgs: sgs, datasets: datasets, multicohort: multicohort]
}

// every per-cohort and per-SG file a cohort to train publishes, which the pre-flight check makes sure don't exist yet.
// Read counts aren't among them: ones that exist are reused
def cohortOutputs(cohort) {
    def files = ['inferred_sex.ped', 'aneuploid_sgs.txt', 'cohort.vcf.bgz', 'cohort.vcf.bgz.tbi'].collect { name -> "${cohort.dir}/${name}" }
    def per_sg = ['intervals.vcf.gz', 'intervals.vcf.gz.tbi', 'segments.vcf.gz', 'segments.vcf.gz.tbi', 'ratios.tsv', 'qc_status.txt']
    (files + cohort.sgs.collectMany { sg -> per_sg.collect { name -> "${cohort.sgDir}/${sg}.${name}" } }).collect { uri -> uri.toString() }
}

// the analysis meta of a cohort VCF. qc_failures is JSON, as metamist_registration takes only strings
def cohortAnalysisMeta(cohort) {
    [
        capture: cohort.capture,
        qc_failures: groovy.json.JsonOutput.toJson(cohort.qc_failures),
        sequencing_type: 'exome',
        'ar-guid': params.arGuid,
    ]
}

// error() inside a channel operator reaches the console only as "Unexpected error", so log the reason first
def fail(message) {
    log.error(message)
    error(message)
}

workflow {
    validateParams()
    checkNoRunRecords()

    def cohort_ids = idList(params.cohorts).unique()
    // A resumed run takes the sheet from the cache, not from Metamist, which would by now see the cohorts its first
    // attempt registered as done. So it carries on with the same cohorts, and the cached pre-flight check lets its own
    // published files through
    def sheet = BUILD_SAMPLESHEET(
        params.accessLevel,
        params.dataset,
        cohort_ids,
        cohort_ids.collect { cohort -> "${cohort}=${params.cohort_captures[cohort]}".toString() },
        params.aligned_ref_fasta,
        countsPath('{dataset}', '{sg_id}'),
        multicohortPath('{cohort_hash}'),
        datasetVcfPath('{dataset}', '{cohort_hash}'),
        runDir(),
    )

    // hold everything until the whole plan has passed the pre-flight check, so a clash fails the run before any work
    // starts
    def checked = PREFLIGHT(
        sheet.map { samplesheet, cohorts_tsv, datasets_tsv, multicohort_tsv ->
            def plan = readSheet(samplesheet, cohorts_tsv, datasets_tsv, multicohort_tsv)
            [plan, plan.cohorts.findAll { cohort -> cohort.kind == 'train' }.collectMany { cohort -> cohortOutputs(cohort) }]
        }
    )
    def cohorts = checked
        .flatMap { plan -> plan.cohorts }
        .branch { cohort ->
            train: cohort.kind == 'train'
            done: true
        }
    def multicohort = checked.map { plan -> plan.multicohort }
    def datasets = checked.flatMap { plan -> plan.datasets }

    cohorts.done.subscribe { cohort -> log.info("${cohort.id}: reusing its registered cohort VCF, ${cohort.vcf}") }
    multicohort.filter { plan -> !plan.make }.subscribe { plan ->
        log.info("the multi-cohort VCF of cohort hash ${plan.cohort_hash} is already registered: ${plan.vcf}")
    }
    datasets.filter { plan -> !plan.make }.subscribe { plan ->
        log.info("${plan.dataset}: its CNV VCF for cohort hash ${plan.cohort_hash} is already registered")
    }

    def ref = [file(params.ref_fasta), file("${params.ref_fasta}.fai"), file(refDict(params.ref_fasta))]
    def settings = [
        exclude_intervals: params.exclude_intervals,
        shards: shards(),
        allosomal_contigs: params.allosomal_contigs,
        block_size: params.num_samples_per_scatter_block,
        max_events: params.gcnv_max_events,
        max_pass_events: params.gcnv_max_pass_events,
        aneuploid_samples: idList(params.aneuploid_samples),
        ploidy_priors: file(params.contig_ploidy_priors),
    ]
    GCNV(cohorts.train, checked.flatMap { plan -> plan.sgs }, ref, settings)

    // each new cohort VCF, once registered if this run registers: a gcnv_cohort_vcf, linked to the cohort, with its
    // capture and QC failures in its meta. [meta, VCF, index]
    def new_vcfs = GCNV.out.vcf
    if (params.register) {
        new_vcfs = REGISTER_COHORT_VCF(
            GCNV.out.vcf.map { cohort, _vcf, _tbi ->
                [cohort, cohort.vcf, [index: "${cohort.vcf}.tbi".toString()], cohortAnalysisMeta(cohort), [cohorts: [cohort.id]]]
            },
            'gcnv_cohort_vcf',
            params.register_wait_minutes,
        )
            .map { cohort -> [cohort.id, cohort] }
            .join(GCNV.out.vcf.map { cohort, vcf, tbi -> [cohort.id, vcf, tbi] })
            .map { _id, cohort, vcf, tbi -> [cohort, vcf, tbi] }
    }
    def done_vcfs = cohorts.done.map { cohort -> [cohort, file(cohort.vcf), file("${cohort.vcf}.tbi")] }

    // every cohort's VCF, in cohort ID order, once all of them have arrived. If a cohort was dropped, its group never
    // completes, and there's no multi-cohort VCF and no dataset CNV VCF: either would take the cohort hash's path,
    // where the complete one could then never be written. [plan, VCFs, indexes]
    def complete = new_vcfs.mix(done_vcfs)
        .combine(checked.map { plan -> plan.cohorts.size() })
        .map { cohort, vcf, tbi, n -> [groupKey('all', n), [cohort.id, vcf, tbi]] }
        .groupTuple()
        .map { _key, items -> [items.toSorted { item -> item[0] }] }
        .combine(multicohort)
        .map { items, plan -> [plan, items.collect { item -> item[1] }, items.collect { item -> item[2] }] }

    // the multi-cohort VCF, made without -0 (a capture's uncovered regions stay ./.) unless registered: [plan, VCF, index]
    def made = MERGE_MULTICOHORT(complete.filter { plan, _vcfs, _tbis -> plan.make }, false).vcf
    if (params.register) {
        made = REGISTER_MULTICOHORT(
            made.map { plan, _vcf, _tbi ->
                def analysis_meta = [cohort_hash: plan.cohort_hash, cohorts: plan.cohorts.join(','), sequencing_type: 'exome', 'ar-guid': params.arGuid]
                [plan, plan.vcf, [index: "${plan.vcf}.tbi".toString()], analysis_meta, [cohorts: plan.cohorts]]
            },
            'cnv',
            params.register_wait_minutes,
        )
            .map { plan -> [plan.id, plan] }
            .join(made.map { plan, vcf, tbi -> [plan.id, vcf, tbi] })
            .map { _id, plan, vcf, tbi -> [plan, vcf, tbi] }
    }
    def multicohort_vcf = made.mix(
        complete.filter { plan, _vcfs, _tbis -> !plan.make }.map { plan, _vcfs, _tbis -> [plan, file(plan.vcf), file("${plan.vcf}.tbi")] }
    )

    // each dataset's CNV VCF, unless registered: [plan, VCF, index]
    def split = SPLIT_BY_DATASET(
        datasets.filter { plan -> plan.make }
            .combine(multicohort_vcf)
            .map { plan, _multicohort, vcf, tbi -> [plan, vcf, tbi] }
    )
    if (params.register) {
        REGISTER_DATASET_VCF(
            split.map { plan, _vcf, _tbi ->
                [plan, plan.vcf, [index: "${plan.vcf}.tbi".toString()], [cohort_hash: plan.cohort_hash, sequencing_type: 'exome', 'ar-guid': params.arGuid], [sgs: plan.sgs]]
            },
            'single_dataset_cnv',
            params.register_wait_minutes,
        )
    }
}
