# nf-gcnv

Germline copy-number variants for exome cohorts, with GATK-gCNV, built in Nextflow.

Takes Metamist cohorts of exome sequencing groups, each with its own capture. For each cohort without a registered
cohort VCF, it trains one GATK-gCNV model: read counts, contig ploidy, an inferred-sex pedigree, GermlineCNVCaller in
shards, per-SG postprocessing, joint segmentation and quality recalculation. It then merges the SGs' calls into a
cohort VCF, written to the cohort's own project and registered as `gcnv_cohort_vcf`. Once every cohort in the run has
a cohort VCF, made or reused, they are merged into a multi-cohort VCF named for the run's cohort hash (`cnv`, in the
analysis dataset). That is split into a dataset CNV VCF for each dataset (`single_dataset_cnv`). It's a port of
`cpg-flow-gcnv` up to its multi-cohort merge, with the same images, command lines, shards and thresholds. There is no
annotation and no seqr loading ([ADR 0002](docs/adr/0002-no-annotation-hail-or-seqr-loading.md)).

A cohort that fails is dropped, and the multi-cohort and dataset CNV VCFs are held back. The other cohorts' VCFs are
still made and registered, and the next run reuses them. Read counts go to each SG's own dataset, and the run records
go to the analysis dataset (`--dataset`). It runs on Google Batch.

Each cohort's capture is given in `cohort_captures`, a map that has to come from a params or config file:

```json
{
  "dataset": "<analysis dataset>",
  "accessLevel": "standard",
  "cohorts": ["COH1", "COH2"],
  "cohort_captures": {
    "COH1": "gs://cpg-common-main/references/exome-probesets/hg38/<capture A>.interval_list",
    "COH2": "gs://cpg-common-main/references/exome-probesets/hg38/<capture B>.interval_list"
  }
}
```

```bash
nextflow run main.nf -params-file params.json --arGuid <guid>

# recovery: relaunch with -resume and the same params. It carries on with the sample sheet it built, and runs only
# the tasks that failed or never ran, then the cross-cohort outputs they held back
nextflow run main.nf -resume ...

# offline wiring check (outputs under <output_root>/<dataset>/). In stub mode the sample sheet comes from the
# directory named by process.withName:BUILD_SAMPLESHEET.ext.stub_samplesheet, holding samplesheet.tsv, cohorts.tsv,
# datasets.tsv and multicohort.tsv. Every reference must be given as a local file: see test/test_nextflow_stub.py
nextflow run main.nf -profile test -stub -c sheet.config --dataset ds --cohorts COH1 --output_root results ...
```

To call a cohort again, delete its published files and its `gcnv_cohort_vcf` analysis, and every multi-cohort VCF
and dataset CNV VCF (file and analysis) whose cohort hash includes it. There is no force option
([ADR 0001](docs/adr/0001-cohort-vcfs-keyed-by-cohort-and-reused.md)).

## Before the first run

- The analysis types `gcnv_cohort_vcf` and `single_dataset_cnv` must exist in Metamist (`cnv` already does).
- The `cpg_container` image (`images/nf-gcnv:<version>-<n>`) must have been built: see [Image](#image).
- Cohorts that `cpg-flow-gcnv` has already called must be registered as `gcnv_cohort_vcf` analyses, or they are
  trained again. `bin/create_cohort_vcf_analyses.py` does this from a cohort-to-capture mapping: see its `--help`.

## To run from Analysis-Runner

Using a local params.json file to supply cohorts, captures, containers, etc.:

```bash
analysis-runner seqera \
  --dataset DATASET \
  --access-level [test|standard|full] \
  --repository https://github.com/populationgenomics/nf-gcnv \
  [--revision dev] \
  --params-file runtime_params.json
```

## Image

`cpg_container` runs the sample sheet, the inferred-sex pedigree, the merges' VCF attribute update and registration.
It's built from this repository's [Dockerfile](Dockerfile): Python 3.13 (as `.python-version`) with the packages in
`uv.lock`, and `bin/`. The GATK and bcftools steps use CPG's tool images, as cpg-flow-gcnv does.

- A push to `main` builds `australia-southeast1-docker.pkg.dev/cpg-common/images/nf-gcnv:<version>-<n>`, where
  `<version>` is the Dockerfile's `ENV VERSION` and `<n>` counts up from 1.
- A push to any other branch builds the same tag into `images-dev`, so a branch can be run for real with
  `--cpg_container australia-southeast1-docker.pkg.dev/cpg-common/images-dev/nf-gcnv:<tag>`.
- CI builds the image on every PR and runs `test/check_image.sh` against it. To do the same locally:

```bash
docker build --platform linux/amd64 -t nf-gcnv:check . && test/check_image.sh nf-gcnv:check
```

## Development

```bash
uv sync
uv run pytest -rs        # stub-run tests need nextflow on PATH
uv run ruff check . && uv run ruff format --check .
nextflow lint main.nf modules subworkflows
```

Documentation:
- [docs/DESIGN.md](docs/DESIGN.md): design brief, flow, outputs, resources, status and open issues
- [GLOSSARY.md](GLOSSARY.md): domain terms
- [docs/adr/](docs/adr/): decisions

Versioning:

This repository adheres to [Semantic Versioning](https://semver.org/), and can be updated using
[uv](https://docs.astral.sh/uv/):

```shell
uv version --bump [patch|minor|major]
```

The version is also the Dockerfile's `ENV VERSION`, and the version in the default `cpg_container` tag in
`nextflow.config`. `test/test_versions.py` fails until all three match. A new version's first image is `<version>-1`.
