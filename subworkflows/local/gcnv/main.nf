/*
 * Per-cohort calling (docs/DESIGN.md, "Per-cohort calling"), as cpg-flow-gcnv's stages from PrepareIntervals to
 * FastCombineGCNVs, each cohort with its own capture. A cohort waits for every one of its SGs at each step, by
 * groupKey: a failed task leaves its cohort's group incomplete, and groupTuple discards an incomplete group, so the
 * cohort is dropped and the rest carry on.
 */

include { PREPARE_INTERVALS } from '../../../modules/local/prepare_intervals'
include { COLLECT_READ_COUNTS } from '../../../modules/local/collect_read_counts'
include { DETERMINE_PLOIDY } from '../../../modules/local/determine_ploidy'
include { INFER_SEX_PEDIGREE } from '../../../modules/local/infer_sex_pedigree'
include { GERMLINE_CNV } from '../../../modules/local/germline_cnv'
include { POSTPROCESS_CALLS ; RECALCULATE_QUALITY } from '../../../modules/local/postprocess_calls'
include { TRIM_SEX_CHROMOSOMES } from '../../../modules/local/trim_sex_chromosomes'
include { JOINT_SEGMENTATION as SEGMENT_BLOCK } from '../../../modules/local/joint_segmentation'
include { JOINT_SEGMENTATION } from '../../../modules/local/joint_segmentation'
include { MERGE as MERGE_COHORT } from '../merge_vcfs'

workflow GCNV {
    take:
    cohorts  // [meta] each cohort to train; meta.sgs is its SG IDs, sorted
    sgs      // [meta] each SG of those cohorts; meta.index is its place in its cohort's sorted SGs
    ref      // [fasta, fai, dict], the run reference
    settings // map: exclude_intervals, shards ([name, contigs] each), allosomal_contigs, block_size, max_events,
             // max_pass_events, aneuploid_samples, ploidy_priors (a file)

    main:
    def shard_names = settings.shards.collect { shard -> shard.name }

    // 1. each distinct capture's intervals: [capture URI, preprocessed, annotated]
    def intervals = PREPARE_INTERVALS(
        cohorts.map { cohort -> cohort.capture }.unique().map { capture -> [[id: file(capture).name, capture: capture], file(capture)] },
        ref,
        settings.exclude_intervals,
    ).map { capture, preprocessed, annotated -> [capture.capture, preprocessed, annotated] }

    // 2. each SG's read counts, made over its cohort's preprocessed intervals unless they exist: [meta, counts, tbi]
    def made = COLLECT_READ_COUNTS(
        sgs.filter { sg -> !sg.counts_exist }
            .map { sg -> [sg.capture, sg] }
            .combine(intervals, by: 0)
            .map { _capture, sg, preprocessed, _annotated ->
                [sg, file(sg.cram), file("${sg.cram}.crai"), file(sg.cram_ref), file("${sg.cram_ref}.fai"), file(sg.cram_dict), preprocessed]
            }
    )
    def counts = made.mix(
        sgs.filter { sg -> sg.counts_exist }.map { sg -> [sg, file(sg.counts), file("${sg.counts}.tbi")] }
    )

    // each cohort, once every SG has its counts: [meta, counts, tbis, preprocessed, annotated]. Files are listed by
    // name, so that a resumed run's tasks match; the commands give the counts in meta.sgs' order
    def inputs = counts
        .map { sg, tsv, tbi -> [groupKey(sg.cohort_id, sg.cohort_size), tsv, tbi] }
        .groupTuple()
        .map { key, tsvs, tbis -> [key.toString(), byName(tsvs), byName(tbis)] }
        .join(cohorts.map { cohort -> [cohort.id, cohort] })
        .map { _id, tsvs, tbis, cohort -> [cohort.capture, cohort, tsvs, tbis] }
        .combine(intervals, by: 0)
        .map { _capture, cohort, tsvs, tbis, preprocessed, annotated -> [cohort, tsvs, tbis, preprocessed, annotated] }

    // 3. ploidy: [meta, filtered intervals, ploidy calls, ploidy model]
    def ploidy = DETERMINE_PLOIDY(inputs, settings.ploidy_priors)

    // 4. the inferred-sex pedigree and the aneuploid SGs: [meta, PED, aneuploid SGs]
    def pedigree = INFER_SEX_PEDIGREE(ploidy.map { cohort, _filtered, calls, _model -> [cohort, calls] }, settings.aneuploid_samples)

    // 5. GermlineCNVCaller, per shard; then each cohort's ploidy calls and shards, once every shard is done:
    // [cohort ID, ploidy calls, shard tarballs]
    def shards = GERMLINE_CNV(
        inputs.map { cohort, tsvs, tbis, _preprocessed, annotated -> [cohort.id, cohort, tsvs, tbis, annotated] }
            .join(ploidy.map { cohort, filtered, calls, _model -> [cohort.id, filtered, calls] })
            .combine(channel.fromList(settings.shards))
            .map { _id, cohort, tsvs, tbis, annotated, filtered, calls, shard -> [cohort, shard, tsvs, tbis, annotated, filtered, calls] }
    )
    def models = ploidy.map { cohort, _filtered, calls, _model -> [cohort.id, calls] }
        .join(
            shards.map { cohort, _shard, tarball -> [groupKey(cohort.id, settings.shards.size()), tarball] }
                .groupTuple()
                .map { key, tarballs -> [key.toString(), byName(tarballs)] }
        )

    // 6. each SG's calls: [meta, intervals VCF, its index, segments VCF, its index, denoised copy ratios]
    def postprocessed = POSTPROCESS_CALLS(
        sgs.map { sg -> [sg.cohort_id, sg] }
            .combine(models, by: 0)
            .map { _id, sg, calls, tarballs -> [sg, calls, tarballs] },
        ref[2],
        shard_names,
        settings.allosomal_contigs,
    )

    // 7. the segments VCF of each aneuploid SG, without X and Y: [meta, segments VCF, its index]
    def segments = postprocessed
        .map { sg, _intervals, _intervals_tbi, vcf, tbi, _ratios -> [sg.cohort_id, sg, vcf, tbi] }
        .combine(pedigree.map { cohort, _ped, aneuploid -> [cohort.id, aneuploid.readLines().collect { line -> line.trim() }] }, by: 0)
        .branch { _id, sg, _vcf, _tbi, aneuploid ->
            trim: sg.id in aneuploid
            keep: true
        }
    def trimmed = TRIM_SEX_CHROMOSOMES(segments.trim.map { _id, sg, vcf, tbi, _aneuploid -> [sg, vcf, tbi] })
    def ready = trimmed.mix(segments.keep.map { _id, sg, vcf, tbi, _aneuploid -> [sg, vcf, tbi] })

    // 8. joint segmentation over each cohort's segments VCFs in SG order, with its pedigree and preprocessed
    // intervals: [meta, [[SG ID, VCF, index]], PED, intervals]. A cohort larger than a block is segmented in blocks
    // first, and the blocks' results then together
    def by_cohort = ready
        .map { sg, vcf, tbi -> [groupKey(sg.cohort_id, sg.cohort_size), [sg.id, vcf, tbi]] }
        .groupTuple()
        .map { key, items -> [key.toString(), items.toSorted { item -> item[0] }] }
        .join(pedigree.map { cohort, ped, _aneuploid -> [cohort.id, cohort, ped] })
        .map { _id, items, cohort, ped -> [cohort.capture, cohort, items, ped] }
        .combine(intervals, by: 0)
        .map { _capture, cohort, items, ped, preprocessed, _annotated -> [cohort, items, ped, preprocessed] }
        .branch { _cohort, items, _ped, _preprocessed ->
            blocks: items.size() > settings.block_size
            whole: true
        }
    def blocks = SEGMENT_BLOCK(
        by_cohort.blocks.flatMap { cohort, items, ped, preprocessed ->
            items.collate(settings.block_size).withIndex().collect { block, i ->
                [cohort, "block_${i}".toString(), block.collect { item -> item[1] }, block.collect { item -> item[2] }, ped, preprocessed]
            }
        },
        ref,
    )
    def from_blocks = blocks
        .map { cohort, name, vcf, tbi -> [groupKey(cohort.id, blockCount(cohort.sg_count, settings.block_size)), [name, vcf, tbi]] }
        .groupTuple()
        .map { key, items -> [key.toString(), items.toSorted { item -> item[0].tokenize('_')[1] as int }] }
        .join(by_cohort.blocks.map { cohort, _items, ped, preprocessed -> [cohort.id, cohort, ped, preprocessed] })
        .map { _id, items, cohort, ped, preprocessed -> [cohort, 'clustered', items.collect { item -> item[1] }, items.collect { item -> item[2] }, ped, preprocessed] }
    def clustered = JOINT_SEGMENTATION(
        from_blocks.mix(
            by_cohort.whole.map { cohort, items, ped, preprocessed ->
                [cohort, 'clustered', items.collect { item -> item[1] }, items.collect { item -> item[2] }, ped, preprocessed]
            }
        ),
        ref,
    )

    // 9. each SG's calls again, against the cohort's clustered breakpoints, with its intervals VCF from step 6, and
    // its QC status: [meta, intervals VCF, its index, segments VCF, its index, ratios, QC status]
    def recalculated = RECALCULATE_QUALITY(
        postprocessed
            .map { sg, intervals_vcf, intervals_tbi, _vcf, _tbi, _ratios -> [sg.cohort_id, sg, intervals_vcf, intervals_tbi] }
            .combine(clustered.map { cohort, _name, vcf, tbi -> [cohort.id, vcf, tbi] }, by: 0)
            .combine(models, by: 0)
            .map { _id, sg, intervals_vcf, intervals_tbi, vcf, tbi, calls, tarballs -> [sg, intervals_vcf, intervals_tbi, vcf, tbi, calls, tarballs] },
        ref,
        shard_names,
        settings.allosomal_contigs,
        settings.max_events,
        settings.max_pass_events,
    )

    // 10. the cohort VCF: every SG's recalculated segments VCF merged, in SG order, missing calls as reference. Each
    // SG's QC status goes into the cohort's meta, as qc_failures: [SG ID: status], for the non-PASS ones
    def cohort_vcf = MERGE_COHORT(
        recalculated
            .map { sg, _intervals_vcf, _intervals_tbi, vcf, tbi, _ratios, qc -> [groupKey(sg.cohort_id, sg.cohort_size), [sg.id, vcf, tbi, qc.text.trim()]] }
            .groupTuple()
            .map { key, items -> [key.toString(), items.toSorted { item -> item[0] }] }
            .join(cohorts.map { cohort -> [cohort.id, cohort] })
            .map { _id, items, cohort ->
                def failures = items.findAll { item -> item[3] != 'PASS' }.collectEntries { item -> [item[0], item[3]] }
                [cohort + [qc_failures: failures], items.collect { item -> item[1] }, items.collect { item -> item[2] }]
            },
        true,
    )

    emit:
    vcf = cohort_vcf.vcf // [meta with qc_failures, cohort VCF, its index]
}

// files in name order, so that the same files always make the same task
def byName(files) {
    files.toSorted { f -> f.name }
}

def blockCount(sg_count, block_size) {
    (sg_count + block_size - 1).intdiv(block_size)
}
