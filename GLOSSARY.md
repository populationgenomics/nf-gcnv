# nf-gcnv

Calling germline copy-number variants in exome sequencing groups, using one GATK-gCNV model per Metamist cohort,
then merging the cohorts' calls into one callset and splitting it by dataset.

## Language

### Metamist and CPG

**Metamist**:
CPG's sample-metadata service, and the system of record for projects, cohorts, sequencing groups and analyses.

**Dataset**:
A Metamist project, named without any `-test` suffix. It owns the buckets that outputs are written to. An SG's
dataset is the one its biological sample belongs to, whichever cohort brought it into a run.
_Avoid_: project (except when you specifically mean the Metamist project name, which may carry `-test`)

**Cohort**:
A named set of sequencing groups in Metamist whose membership never changes. Here it is also the unit that one gCNV
model is trained on, so all of its SGs share a capture. Cohorts in one run must not share SGs.

**Sequencing group (SG)**:
All of the sequencing data for one biological sample, of one sequencing type and technology.
_Avoid_: sample

**Analysis**:
A Metamist record of an output, linked to the SGs or cohorts it covers. It's trusted when it is active and completed.

**Registration**:
Creating an analysis for a finished output.

### Per-cohort calling

**Capture**:
The exome target regions an SG was sequenced with, given as an interval list. Each cohort has exactly one.
_Avoid_: bait set, intervals (alone)

**Read counts**:
One SG's read depth in each bin of its capture. Made once per SG and reused by any later run.

**gCNV model**:
The ploidy and copy-number models GATK-gCNV fits to one cohort's read counts. An intermediate; never reused across
runs on its own.
_Avoid_: cohort model, shards

**Aneuploid SG**:
An SG whose inferred sex chromosomes are not cleanly XX or XY. Its X and Y calls are removed before joint
segmentation. Found automatically in the same run, or named by hand.

**Inferred-sex pedigree**:
A cohort's Metamist pedigree with each SG's sex replaced by the one gCNV infers from its X and Y ploidy.

**Joint segmentation**:
Reconciling the breakpoints of every SG's calls in a cohort, so that the same event has the same boundaries in every
SG, after which each SG's call quality is recalculated.

**QC status**:
Per-SG verdict after joint segmentation: `PASS`, or too many events / too many passing events. It doesn't remove the
SG from any callset; the failures are recorded on the cohort VCF.

**Cohort VCF**:
The merged, jointly segmented CNV calls of every SG in one cohort. Identified by its cohort, and tied to the capture
it was made with. Once one is recorded, no later run makes it again, whichever pipeline made it.
_Avoid_: joint call, gcnv_joint_call, combined calls

### Across cohorts

**Cohort hash**:
The identity of a run's set of cohorts: a hash of their sorted cohort IDs. Two runs with the same cohort hash need the
same multi-cohort VCF and dataset CNV VCFs.
_Avoid_: SG hash (two different cohort sets can hold the same SGs but different models), output version

**Multi-cohort VCF**:
The cohort VCFs of one cohort hash merged into one callset. Where a cohort's capture didn't cover a region, its SGs
have no call there, not a reference call. Made only when every one of its cohorts has a cohort VCF.
_Avoid_: multicohort callset, pseudocallset, merged VCF

**Dataset CNV VCF**:
One dataset's SGs taken from a multi-cohort VCF, keeping only sites where at least one of them carries a CNV.
Unannotated: its consumers (talos, seqr) annotate it themselves.
_Avoid_: annotated CNV VCF (that's cpg-flow-gcnv's annotated output, which this isn't), split VCF
