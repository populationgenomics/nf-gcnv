---
status: accepted
---

# The port stops at unannotated dataset CNV VCFs, with no Hail, Cromwell or seqr loading

cpg-flow-gcnv went on from the multi-cohort VCF to:

- GATK-SV's AnnotateVcf, through Cromwell;
- STRVCTVRE;
- a per-dataset split;
- Hail MatrixTables and an Elasticsearch index for seqr.

nf-gcnv ports the calling up to the multi-cohort VCF and adds a per-dataset split. It drops every annotation, Hail
and Cromwell step. talos and seqr are moving to take unannotated VCFs and annotate them themselves, so the pipeline's
job ends at the calls. It depends on neither a Hail backend nor a Cromwell server.

The dataset CNV VCF is registered as a new type, `single_dataset_cnv`, and not as cpg-flow-gcnv's
`single_dataset_cnv_annotated`. Today talos takes the latest `single_dataset_cnv_annotated` for exome cohorts, and
reads SVAnnotate's gene consequences (`PREDICTED_LOF`, `PREDICTED_BREAKEND_EXONIC`) from it. An unannotated VCF under
that type would replace the annotated one, and talos would find no CNV genes, without any error. With a type of its
own, the unannotated VCF is picked up only by consumers that ask for it.

## Consequences

- Until talos and seqr read `single_dataset_cnv`, they keep using the last annotated VCF and index cpg-flow-gcnv made
  for each dataset, and don't see calls from this pipeline.
- `single_dataset_cnv_annotated` and `es-index` (CNV) are no longer made by anything. Once their consumers have
  moved, they can be retired.
