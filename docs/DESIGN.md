# nf-gcnv: design brief

This pipeline calls germline copy-number variants in the exome sequencing groups of a set of Metamist cohorts. It
trains one GATK-gCNV model per cohort, and jointly segments each cohort's calls into a cohort VCF. It then merges the
cohort VCFs into one multi-cohort VCF, and splits that into a dataset CNV VCF for each dataset. It's a Nextflow
(≥ 26.04, strict syntax) pipeline that runs on Google Batch, and it can be tested offline with stub runs.

It ports `cpg-flow-gcnv`, a Hail Batch / cpg-flow workflow, up to and including its multi-cohort merge
(`MergeCohortsgCNV`), and adds a per-dataset split. Up to that point the port is faithful: it uses the same tool
versions, images, command lines, shards and thresholds, and changes behaviour only where this document says so.
Nothing after the merge is ported: no annotation, no Hail and no Cromwell (ADR 0002). Everything around the analysis
follows the conventions of `nf-mitoreport`, `nf-align` and `nf-combine`.

Terms are defined in [GLOSSARY.md](../GLOSSARY.md). Decisions are recorded in [adr/](adr/):

- [ADR 0001](adr/0001-cohort-vcfs-keyed-by-cohort-and-reused.md): how cohort VCFs and cross-cohort outputs are
  identified and reused;
- [ADR 0002](adr/0002-no-annotation-hail-or-seqr-loading.md): why the pipeline stops at unannotated dataset CNV VCFs.

## Changes from cpg-flow-gcnv

| cpg-flow-gcnv                                                                                 | nf-gcnv                                                                                                       |
|-----------------------------------------------------------------------------------------------|---------------------------------------------------------------------------------------------------------------|
| one `intervals_path` for the whole run                                                        | a capture per cohort, from `cohort_captures`; `PrepareIntervals` runs once per distinct capture               |
| per-cohort outputs in the run's analysis dataset, reused if the files exist                   | in the cohort's own project; the cohort VCF is registered as `gcnv_cohort_vcf` and reused when registered     |
| nothing registered per cohort                                                                 | `gcnv_cohort_vcf`, linked to the cohort, with its capture and QC failures in the meta                         |
| aneuploid SGs trimmed only on a rerun (`aneuploidies.txt` is read when the run is planned)    | trimmed in the same run that detects them, plus any named in `aneuploid_samples`                              |
| `qc_status.txt` written and ignored                                                           | still written, and still doesn't filter; non-`PASS` SGs are listed in the cohort VCF's meta                   |
| `bcftools merge -0` (missing-to-ref) for both merges                                          | kept within a cohort; dropped from the multi-cohort merge, so a capture's uncovered regions stay `./.`        |
| multi-cohort VCF at a cpg-flow `output_version` path, registered as `cnv`                     | keyed by cohort hash, registered as `cnv` with `cohort_hash` in the meta, reused when registered              |
| `AnnotateCNV` (AnnotateVcf via Cromwell), STRVCTVRE                                           | dropped (ADR 0002)                                                                                            |
| `SplitAnnotatedCnvVcfByDataset` (`single_dataset_cnv_annotated`), all sites                   | a split of the unannotated multi-cohort VCF (`single_dataset_cnv`), keeping only sites with a carrier         |
| `AnnotateCohortCnv`, `AnnotateDatasetCnv`, `MtToEsCnv` (Hail, Elasticsearch)                  | dropped (ADR 0002)                                                                                            |
| one reference for every step, including decoding CRAMs                                       | `CollectReadCounts` uses the CRAM analysis's `meta.ref_fasta`; every other step uses the run reference        |
| a missing CRAM raises when the run is planned                                                 | a cohort SG that has no CRAM, or isn't an exome, fails the sample sheet                                       |
| one failure stops the whole run                                                               | a failed cohort is dropped after one retry, and the cross-cohort outputs are held back                        |
| `force_stages`, `check_expected_outputs`                                                      | no force: an output is redone by deleting it and its analysis (ADR 0001)                                      |
| QC status: an SG with no (passing) non-reference segments gets an empty count, so `EXCESSIVE_*` | counts start at 0, so such an SG is `PASS`                                                                  |
| cohort merge in Metamist's SG order                                                           | in sorted SG order, as every other per-cohort step                                                            |
| the inferred sex written to the PED's phenotype column, so segmentation got the reported sex  | written to the sex column, so `JointGermlineCNVSegmentation` gets the inferred sex (`0` for aneuploid SGs)    |

## Scope of a run

A run processes one or more cohorts, all of exome SGs. Each cohort has one capture, and cohorts in a run must not
share SGs. Read counts go to each SG's own dataset. A cohort's outputs go to the cohort's own project. The
multi-cohort VCF goes to the analysis dataset. Each dataset CNV VCF goes to its own dataset. The run's own records go
to the analysis dataset. The service account needs read and write access to the main buckets of every project
involved.

| param                     | meaning                                                                                                                       |
|---------------------------|-------------------------------------------------------------------------------------------------------------------------------|
| `dataset`                 | the analysis dataset: the run's records and the multi-cohort VCF go to its bucket                                             |
| `cohorts`                 | the cohorts to process. Mandatory, and the only input: there is no `sgids` or `samplesheet` input                             |
| `cohort_captures`         | map from cohort ID to its capture's interval list. Every cohort in `cohorts` must be in it                                    |
| `accessLevel`             | `full` / `standard` (equivalent), or `test`. Selects `<project>` or `<project>-test` in Metamist, and the `-main` or `-test` buckets |
| `arGuid`                  | analysis-runner GUID, used in resource labels, the run-records directory and every registered analysis. Mandatory             |
| `register`                | default `true`. If `false`, outputs are written but not registered (§6)                                                       |
| `register_wait_minutes`   | default 30. How long registration waits for `publishDir` to finish copying a file before it fails (§6)                        |
| `output_root`             | tests only: replaces every bucket root                                                                                        |
| `ref_fasta`               | the run reference, used by every step except `CollectReadCounts`. Defaults to the DRAGEN-masked FASTA, as cpg-flow-gcnv's `references.broad.ref_fasta` is: `gs://cpg-common-main/references/hg38/v0/dragen_reference/Homo_sapiens_assembly38_masked.fasta` |
| `aligned_ref_fasta`       | the reference for CRAMs whose analysis has no `meta.ref_fasta`. Defaults to the same DRAGEN-masked FASTA                      |
| `contig_ploidy_priors`    | as cpg-flow-gcnv's `references.gatk_sv.contig_ploidy_priors`                                                                  |
| `exclude_intervals`       | default `['chrM']`                                                                                                            |
| `interval_shards`         | the GermlineCNVCaller shards, as cpg-flow-gcnv's `workflow.interval_shards` (10 shards, chr1 alone to chr21–22+X+Y)           |
| `allosomal_contigs`       | default `['chrX', 'chrY']`                                                                                                    |
| `num_samples_per_scatter_block` | default 10: the block size for hierarchical joint segmentation                                                          |
| `gcnv_max_events`, `gcnv_max_pass_events` | the QC status thresholds, default 320 and 30                                                                  |
| `aneuploid_samples`       | default empty. SG IDs whose X and Y calls are trimmed, in addition to those detected                                          |
| `*_container`             | `gatk_gcnv_container` and `bcftools_container`, as in cpg-flow-gcnv's `images`, plus `cpg_container`, built from this repo's Dockerfile (metamist, cpg_utils and `bin/`) |

There is no `sequencing_type`: gCNV is exome-only. Genomes get their CNVs from GATK-SV.

## Flow

```
--cohorts ─ BUILD_SAMPLESHEET ─▶ samplesheet.tsv (one row per SG of a cohort to train)
                                 cohorts.tsv     (one row per cohort: train or done)
                                 datasets.tsv    (one row per dataset)
                                 multicohort.tsv (the cohort hash, and its multi-cohort VCF)
                                         │
                                         ▼
                                     PREFLIGHT ─ any per-cohort or per-SG output exists ─▶ fail
                                         │
       ┌─────────────────────────────────┴──────────────────────────────────────┐
       ▼ cohorts to train                                                       ▼ done cohorts
 PREPARE_INTERVALS (per capture)                                                │
       │                                                                        │
 COLLECT_READ_COUNTS (per SG, unless counts exist)                              │
       │                                                                        │
 DETERMINE_PLOIDY ─▶ INFER_SEX_PEDIGREE                                         │
       │                     │                                                  │
 GERMLINE_CNV (× shards)     │                                                  │
       │                     │                                                  │
 POSTPROCESS_CALLS (per SG)  │                                                  │
       │                     ▼                                                  │
 TRIM_SEX_CHROMOSOMES (aneuploid SGs) ─▶ JOINT_SEGMENTATION                     │
                                                │                               │
                                RECALCULATE_QUALITY (per SG)                    │
                                                │                               │
                                  MERGE_COHORT ─▶ REGISTER_COHORT_VCF           │
                                                        │ cohort VCF            ▼ cohort VCF
                                                        └───────────┬───────────┘
                                                                    ▼ once every cohort has arrived
                                                     unless registered: MERGE_MULTICOHORT ─▶ REGISTER_MULTICOHORT
                                                                    │
                                                                    ▼ per dataset, unless registered
                                                     SPLIT_BY_DATASET ─▶ REGISTER_DATASET_VCF
```

### 1. Sample sheet (`BUILD_SAMPLESHEET`, `bin/build_samplesheet.py`)

- One GraphQL query covering the cohorts and their SGs. For each cohort it fetches the cohort's project, and its
  analyses (`cohort.analyses` takes no filters, so active, completed `gcnv_cohort_vcf`s are picked in Python). For
  each SG it fetches the sample's project and participant, and the SG's active `cram` analyses.
- Then one query per involved project (every SG's project, and the analysis dataset's): its pedigree
  (`pedigree(replaceWithFamilyExternalIds: false)`, as cpg-flow reads it), and its active `cnv` and
  `single_dataset_cnv` analyses. Metamist's GraphQL has no parents on a participant, only in a project's pedigree,
  so the pedigree (family, parents, sex, affected) can't come through the first query.
- **These fail the run.** Errors are collected and reported together.
  - A cohort that's missing, inactive or empty, or isn't in `cohort_captures`.
  - Two cohorts that share an SG.
  - A cohort or SG whose project's `-test` suffix doesn't match `accessLevel`.
  - An SG with no active, completed `cram` analysis.
  - An SG that isn't a short-read exome. A cohort is a gCNV model, and a cohort VCF has to hold every one of its
    SGs, so there is no skipping an SG.
- **Done cohort:** a cohort with an active, completed `gcnv_cohort_vcf`. Its row records the VCF, and the VCF's
  existence is checked. If it's missing, the run fails: a result is redone by deleting both its files and its
  analysis, so a half-deleted one is a mistake to fix by hand. If the analysis's `meta.capture` isn't the cohort's
  entry in `cohort_captures`, the run fails (ADR 0001). A done cohort's SGs aren't in the sample sheet.
- **Cohort to train:** every other cohort. Its SGs get one row each, which records:
  - the CRAM (highest analysis ID wins);
  - its reference, from `meta.ref_fasta`, or `aligned_ref_fasta` if that's missing;
  - whether its read counts exist, at the path in §5. If the counts exist without their `.tbi`, or the `.tbi`
    without the counts, the run fails.
  - the SG's PED fields (family, father, mother, sex, phenotype), as cpg-flow's `get_ped_dict` makes them:
    - SG IDs as individual IDs;
    - the participant ID as the family ID when there's no family;
    - `0` for a parent who isn't an SG in the same cohort.
- **Cohort hash:** nf-combine's formula applied to the run's cohort IDs, done and to-train alike. That is, the
  first 38 hex characters of the SHA-256 of the sorted cohort IDs, joined, followed by `_<count>`.
- `cohorts.tsv` has one row per cohort: its ID, project, capture, `kind` (`train|done`), SG count and, if done, its
  cohort VCF.
- `datasets.tsv` has one row per dataset of an SG in any of the cohorts. Each row records:
  - the dataset's SG IDs;
  - whether an active `single_dataset_cnv` with the run's `cohort_hash` exists.

- `multicohort.tsv` has one row: the cohort hash, the cohorts, whether an active `cnv` with that `cohort_hash`
  exists in the analysis dataset, and if so its VCF (which must exist). If a multi-cohort VCF or a dataset CNV VCF
  exists at its hash path but has no analysis, the run fails, and the error asks for the file to be registered or
  deleted by hand.
- Existence checks use `cpg_utils`' directory-cached `exists`, as nf-combine does.

Sample sheet columns: `cohort_id, cohort_project, capture, sg_id, dataset, cram, cram_ref, counts_exist, family,
father, mother, sex, phenotype`. `datasets.tsv`: `dataset, sg_ids` (comma-separated)`, registered`.
`multicohort.tsv`: `cohort_hash, cohorts, registered, vcf`. `cohort_project` and `dataset` are dataset names,
without `-test`.

### 2. Pre-flight (`PREFLIGHT`, `exec:`)

Files are never overwritten: CPG's bucket permissions don't allow it, and `publishDir` with `overwrite: false`
skips an existing target silently. So, as in nf-mitoreport:

- **Run records:** the run fails if `<analysis dataset bucket>/gcnv_samplesheets/<arGuid>/samplesheet.tsv` already
  exists (skipped on `-resume`).
- **Per-cohort and per-SG outputs:** every file a cohort to train would publish is checked, one directory listing
  per destination. Read counts are left out, because ones that exist are reused, not remade. If any exist, the run
  fails and lists them all. The step is a native process, so it is cached on `-resume`, and it writes a
  `preflight.passed` marker.
- **Cross-cohort outputs** are covered by the sample sheet's checks: an existing, registered one is done, and an
  existing, unregistered one fails the run.

### 3. Per-cohort calling

The same as cpg-flow-gcnv's stages from `PrepareIntervals` to `FastCombineGCNVs`, with the run's per-cohort captures:

1. **Prepare intervals,** once per distinct capture among the cohorts to train: `PreprocessIntervals` (excluding
   `exclude_intervals`, `--padding 250 --bin-length 0`) then `AnnotateIntervals`, against the run reference.
2. **Read counts,** per SG, unless they exist: `CollectReadCounts` over its cohort's preprocessed intervals, with the
   CRAM's own reference, then bgzip and `IndexFeatureFile`.
3. **Ploidy,** per cohort, with read counts in the cohort's sorted SG order: `FilterIntervals`, then
   `DetermineGermlineContigPloidy` with `contig_ploidy_priors`.
4. **Inferred-sex pedigree:** `upgrade_ped_with_inferred_sex.py` over the ploidy calls and the cohort's PED. Each
   SG's sex column is replaced by its inferred sex. An SG whose X and Y ploidy isn't cleanly 2/0 or 1/1 gets sex `0`,
   and is listed as aneuploid.
5. **GermlineCNVCaller,** one task per entry in `interval_shards`, `--run-mode COHORT`, over the filtered intervals
   with the ploidy calls.
6. **Postprocess calls,** per SG, by its index in the sorted SG order: `PostprocessGermlineCNVCalls` over every
   shard, which gives its intervals VCF, segments VCF and denoised copy ratios.
7. **Trim sex chromosomes:** for every aneuploid SG, the segments VCF is cut down to chr1–chr22. An SG is aneuploid
   if the inferred-sex pedigree listed it (step 4, in this run) or it's in `aneuploid_samples`. This is a data
   dependency, not something read when the run is planned, so the first run trims them (cpg-flow-gcnv didn't).
8. **Joint segmentation:** `JointGermlineCNVSegmentation` over the segments VCFs (trimmed where trimmed), with the
   inferred-sex pedigree and the preprocessed intervals. A cohort with more than `num_samples_per_scatter_block` SGs
   is segmented in blocks of that size first, and the blocks' results are then segmented together.
9. **Recalculate quality,** per SG: `PostprocessGermlineCNVCalls` again, with the clustered breakpoints and the SG's
   intervals VCF. Then the QC status: `PASS` if the SG has fewer than `gcnv_max_events` non-reference segments and
   fewer than `gcnv_max_pass_events` passing ones, else `EXCESSIVE_NUMBER_OF_EVENTS` or
   `EXCESSIVE_NUMBER_OF_PASS_EVENTS`. The status filters nothing.
10. **Merge the cohort:** `bcftools merge -m all -0` over every SG's recalculated segments VCF (passed through for a
    one-SG cohort), then `norm -m -any`, then `update_vcf_attributes.py` (SVLEN, END, and `CNV_<chrom>_<start>_<end>_<alt>`
    IDs; reference-only rows dropped), then bgzip and index. The result is the **cohort VCF**. `-0` is kept here:
    every SG in a cohort shares a capture, so a missing call is a reference call. As in cpg-flow-gcnv, these are
    three tasks (`MERGE_VCFS`, `UPDATE_VCF_ATTRIBUTES` in `cpg_container`, `INDEX_VCF`), as the bcftools image has
    no Python; the multi-cohort merge is the same subworkflow.

### 4. Cross-cohort outputs

Every cohort VCF, whether made or reused, is collected with `groupKey('all', n)` and `groupTuple()`, where `n` is the
number of cohorts in `cohorts.tsv`. If a cohort was dropped, the group never completes, and `groupTuple` discards an
incomplete group when its input ends. So the run makes **no multi-cohort VCF and no dataset CNV VCFs**. Writing them
without that cohort would take the cohort hash's path, and the complete version could then never be written there.

- **Multi-cohort VCF** (if the sheet says none is registered): the cohort VCFs merged as in step 10, but **without
  `-0`**. The cohorts' captures can differ, and an SG has no call where its capture has no target, not a reference
  call. The same `norm`, `update_vcf_attributes.py`, bgzip and index follow.
- **Dataset CNV VCF,** per dataset, if none is registered for the hash: `bcftools view -S <dataset's SGs>
  --force-samples -c 1 -W=tbi` over the multi-cohort VCF (the one just made, or the registered one). `-c 1` keeps only
  sites with at least one carrier in the dataset, where cpg-flow-gcnv kept every site.

A new cohort reaches the group after `REGISTER_COHORT_VCF`, or after `MERGE_COHORT` if the run doesn't register.

### 5. Outputs

All under `exome/`, as cpg-flow-gcnv's were (its `sequencing_subdir()`). `<cp>` is the cohort's project.

| file                                                         | where                                                                       |
|--------------------------------------------------------------|-----------------------------------------------------------------------------|
| read counts (+ `.tbi`)                                       | `gs://cpg-<ds>-main/exome/gcnv/<sg>.counts.tsv.gz` (cpg-flow-gcnv's path)   |
| inferred-sex pedigree                                        | `gs://cpg-<cp>-main/exome/gcnv/<cohort>/inferred_sex.ped`                   |
| aneuploid SGs (detected, plus `aneuploid_samples`)           | `gs://cpg-<cp>-main/exome/gcnv/<cohort>/aneuploid_sgs.txt`                  |
| per-SG intervals and segments VCFs (+ `.tbi`), after recalculation | `gs://cpg-<cp>-main/exome/gcnv/<cohort>/sg/<sg>.{intervals,segments}.vcf.gz` |
| per-SG denoised copy ratios and QC status                    | `gs://cpg-<cp>-main/exome/gcnv/<cohort>/sg/<sg>.{ratios.tsv,qc_status.txt}` |
| cohort VCF (+ `.tbi`)                                        | `gs://cpg-<cp>-main/exome/gcnv/<cohort>/cohort.vcf.bgz`                     |
| multi-cohort VCF (+ `.tbi`)                                  | `gs://cpg-<analysis dataset>-main/exome/gcnv/multicohort/<cohort_hash>.vcf.bgz` |
| dataset CNV VCF (+ `.tbi`)                                   | `gs://cpg-<ds>-main/exome/gcnv/<cohort_hash>/dataset.vcf.bgz`               |
| run records                                                  | `gs://cpg-<analysis dataset>-main/gcnv_samplesheets/<arGuid>/`              |

The preprocessed and annotated intervals, the ploidy calls and model, the shard tarballs, the per-SG VCFs from
before segmentation, the trimmed VCFs and the segmentation blocks stay in the work directory. Only the cohort VCF is
ever reused, so nothing else is needed again.

`-main` becomes `-test` at the test access level. `publishDir` is set in `conf/base.config`, with `mode: 'copy',
overwrite: false`. There is no `output {}` block, because workflow outputs can only publish to one bucket.

### 6. Registration (`REGISTER_*`)

Registration happens in a process that calls `python3 -m cpg_utils.metamist_registration`. That process first polls
until the published file exists, because `publishDir` copies asynchronously. Its `--meta` takes `key=value` strings
only, so `qc_failures` is a JSON string (`{"CPG1":"EXCESSIVE_NUMBER_OF_EVENTS"}`) and `cohorts` comma-separated.

| type                 | project                 | output           | secondary files | linked to                         | meta                                                                    |
|----------------------|-------------------------|------------------|-----------------|-----------------------------------|-------------------------------------------------------------------------|
| `gcnv_cohort_vcf`    | the cohort's            | cohort VCF       | `index`         | the cohort                        | `capture`, `qc_failures` (SG → status, non-`PASS` only), `sequencing_type = exome`, `ar-guid` |
| `cnv`                | the analysis dataset's  | multi-cohort VCF | `index`         | every cohort behind the hash      | `cohort_hash`, `cohorts`, `sequencing_type = exome`, `ar-guid`          |
| `single_dataset_cnv` | the dataset's           | dataset CNV VCF  | `index`         | the dataset's SGs behind the hash | `cohort_hash`, `sequencing_type = exome`, `ar-guid`                     |

`gcnv_cohort_vcf` and `single_dataset_cnv` have to exist in Metamist before a run that registers. `cnv` already
does.

With `register = false`, every output is still written. But the next run won't know the cohort VCFs are done, and
will find them as unregistered files at their paths, so it fails the pre-flight check until they're registered or
deleted by hand.

### 7. Failures

- **Per-cohort tasks** are retried once. OOM (137, 140) and Google Batch VM faults (50001–50004, 50006) retry on the
  next machine size; other failures retry on the same one. A second failure is **ignored**. The cohort is dropped,
  and so are the cross-cohort outputs. The other cohorts carry on, so their cohort VCFs are made and registered and
  can be reused by the next run, and the run exits 0.
- **A failed read count** drops its SG's cohort, the same as any other per-cohort task.
- **Registration** is retried once and then ignored. A cohort whose registration failed doesn't reach the group, so
  the cross-cohort outputs are held back too.
- **Cross-cohort tasks** (merge, split, their registration) are retried in the same way. A failed dataset split
  drops only that dataset's CNV VCF.
- **`BUILD_SAMPLESHEET`, `PREFLIGHT` and the run-records check** fail the whole run.
- **Recovery** is `-resume`, or a new run once the cause is fixed. A dropped cohort has no `gcnv_cohort_vcf`, so a
  new run trains it again, after its partial files (if any) are deleted so that the pre-flight check passes. The
  cross-cohort outputs are then made by that run.
- **Reanalysis** (ADR 0001): delete the cohort's published files and its `gcnv_cohort_vcf` analysis, and every
  multi-cohort VCF and dataset CNV VCF (file and analysis) whose hash includes it.

## Adopting cpg-flow-gcnv's cohort VCFs

cpg-flow-gcnv registered nothing per cohort, so its cohorts would be trained again. `create_cohort_vcf_analyses.py`
(modelled on nf-mitoreport's `create_mitoreport_analyses.py`) registers them as they are. It takes a cohort-to-capture
mapping from the operator, since cpg-flow-gcnv didn't record captures. For each cohort, it looks in the given
analysis datasets for `gs://cpg-<ds>-main/exome/gcnv/<cohort>/FastCombineGCNVs/gcnv_joint_call.vcf.bgz` (+ `.tbi`).
Each one found is registered in the cohort's project as a `gcnv_cohort_vcf` at its existing path. Its meta has
`qc_failures` read from the cohort's `RecalculateClusteredQuality/*.qc_status.txt` where those exist, and
`adopted_from = cpg-flow-gcnv`. A cohort found in more than one analysis dataset is reported, not registered.

## Resources (`conf/base.config`)

The resources are carried over from cpg-flow-gcnv's job definitions and expressed as an exact `machineType` for each
attempt, as nf-align does, with spot VMs (`maxSpotAttempts = 3`). `withName:` selectors are used rather than labels.
Containers are set by closures over params.

| task                       | cpg-flow-gcnv request                                  |
|----------------------------|--------------------------------------------------------|
| `PREPARE_INTERVALS`        | default                                                |
| `COLLECT_READ_COUNTS`      | highmem, 2 CPU, 10 GB storage                          |
| `DETERMINE_PLOIDY`         | highmem, 2 CPU, 10 GB storage                          |
| `GERMLINE_CNV`             | highmem, 8 CPU, 52 GB, 10 GB storage                   |
| `POSTPROCESS_CALLS`, `RECALCULATE_QUALITY` | highmem, 2 CPU, 20 GB storage          |
| `JOINT_SEGMENTATION`       | highmem, 2 CPU, 10 GB storage                          |
| `MERGE_*`, `SPLIT_BY_DATASET` | 10 GB storage                                       |

## Testing

As in the sibling repos:

- `test/test_build_samplesheet.py` validates the query against the metamist client's bundled schema. It runs rows,
  the cohort hash, the PED fields and the errors against Metamist-shaped dicts from `conftest.py`, with `query` and
  `exists` monkeypatched.
- `test/test_nextflow_stub.py` runs `nextflow run main.nf -stub -profile test`. The sheet that `BUILD_SAMPLESHEET`'s
  stub hands over is built from `conftest`, and a test may edit it first. Placeholder files stand in for the
  references and data. The fixture has three cohorts across two datasets: two captures, one done cohort, one cohort
  with existing read counts, and one aneuploid SG. The tests assert on:
  - the published layout;
  - the registration commands (rendered with `--dry`);
  - which SGs' segments VCFs were trimmed, including a detected aneuploidy and one from `aneuploid_samples`;
  - that the multi-cohort merge has no `-0` and the cohort merge does;
  - what the dataset split was given;
  - which tasks ran: done cohorts and existing counts aren't redone, and registered cross-cohort outputs aren't
    remade.

  Failures are injected with `beforeScript`, to check a dropped cohort and the held-back cross-cohort outputs. The
  tests are skipped when `nextflow` isn't on PATH.
- `upgrade_ped_with_inferred_sex.py` and `update_vcf_attributes.py` have unit tests.
- `test/test_versions.py` and `test/check_image.sh` as in nf-mitoreport.
- CI runs ruff, pytest (with Nextflow installed, so the stub tests run) and `nextflow lint`, and builds the image
  and runs `test/check_image.sh` against it.

## Accepted gaps

- **Read counts are reused by existence.** Counts made against a different capture from the SG's cohort's would be
  reused without notice. An SG's capture doesn't change, so this is theoretical.
- **Reanalysis is manual,** and if a deleted cohort VCF's cross-cohort outputs are forgotten, the stale ones are
  reused (ADR 0001).
- **An archived SG stays in its cohort's VCF,** since the cohort VCF is reused by cohort ID.
- **Concurrent runs** for the same cohort can both pass the pre-flight check. The second run's publish is skipped
  silently, and it registers the first run's files.
- **talos and seqr don't see this pipeline's calls** until they read `single_dataset_cnv` (ADR 0002).
- **cpg-flow-gcnv's multi-cohort `cnv` analyses** carry no `cohort_hash`, so they are ignored, and every cohort set's
  first nf-gcnv run rebuilds its multi-cohort VCF from the cohort VCFs.

## Open questions

These were not settled in design. The current plan for each:

- **A seqr-ready dataset VCF.** nf-combine and nf-gatk-sv write a copy reheadered to participant IDs for seqr. Until
  seqr's loader defines what it takes for gCNV, the plan is none: the dataset CNV VCF uses SG IDs.
- **Joint segmentation across hierarchical blocks** uses the whole cohort's inferred-sex pedigree for each block, as
  cpg-flow-gcnv did.
- **Sex `0` in the inferred-sex pedigree.** The inferred sex now goes into the PED's sex column (cpg-flow-gcnv put
  it in the phenotype column), so the aneuploid SGs reach `JointGermlineCNVSegmentation` with sex `0`. Whether GATK
  accepts that, and what it then does with their chrX and chrY, is unchecked. The first test run will show it (see
  "Before the first real run"). If it doesn't, the fallback is the reported sex for those SGs.

## Implementation status (2026-12-16)

Implemented in two pieces. Both are done.

**Piece 1:** the Python scripts and the Nextflow pipeline, with their tests.

- `bin/build_samplesheet.py`, `bin/upgrade_ped_with_inferred_sex.py`, `bin/update_vcf_attributes.py` and
  `bin/create_cohort_vcf_analyses.py`, each with tests in `test/`.
- `main.nf`, `nextflow.config`, `conf/base.config`, `modules/local/*`, `subworkflows/local/{gcnv,merge_vcfs}`.
  Retry sizing reads `task.previousTrace.get('exit')`: an OOM or VM fault moves to the second machine size, and any
  other failure stays on the first.
- `test/test_nextflow_stub.py`: the stub suite described under Testing.

**Piece 2:** the stub suite fixed, the image, CI and docs.

- The joint segmentation stub now records its `-V` arguments as the script passes them (`vcfs/<name>`), and the two
  segmentation tests expect that.
- The inferred sex goes into the PED's sex column (see "Changes from cpg-flow-gcnv" and "Open questions").
- `Dockerfile`, `.dockerignore`, `test/check_image.sh` (each script's `--help`, the registration imports, `ps`, `tar`,
  and `update_vcf_attributes.py` on a two-row VCF) and `test/test_versions.py`, as in nf-mitoreport.
- `.github/workflows/`: `lint.yaml`, `test.yaml` (pytest with Nextflow 26.10.3, `nextflow lint`, then the image
  build and `check_image.sh`), `build_deploy_main.yaml` and `dev_auto_build.yaml`, as in nf-mitoreport.
- `README.md`.

State at handoff: all 73 tests pass (40 unit, 33 stub), ruff is clean, and `nextflow lint` is clean. The image
wasn't built locally, because no Docker daemon was running. Its first build is CI's. `check_image.sh`'s VCF check was
run outside the image and gives the expected row.

**Before the first real run:**

1. Create the `gcnv_cohort_vcf` and `single_dataset_cnv` analysis types in Metamist.
2. Run `create_cohort_vcf_analyses.py` over the cohorts cpg-flow-gcnv has already called, with their captures.
3. Run at the test access level on a small cohort with a known capture, and include an SG that is aneuploid, or
   named in `aneuploid_samples`, so that sex `0` reaches `JointGermlineCNVSegmentation`. Compare the cohort VCF with
   cpg-flow-gcnv's for the same cohort. Differences are expected on chrX and chrY, where segmentation now gets the
   inferred sex, and for aneuploid SGs, which are now trimmed in the first run.
