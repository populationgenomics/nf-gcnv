---
status: accepted
---

# Cohort VCFs are identified by cohort ID and reused; cross-cohort outputs by cohort hash

A cohort's gCNV model is trained on all of its SGs, and a Metamist cohort's membership can never change. So a cohort
VCF is identified by its cohort ID alone. It is written under the cohort's own project, and registered as a
`gcnv_cohort_vcf` analysis linked to the cohort, with its capture in the meta. Any run whose cohorts include it reuses
it, so adding a new cohort to a callset only trains that cohort. The multi-cohort VCF and dataset CNV VCFs are
identified by the cohort hash (a hash over sorted cohort IDs), and are reused when one is already registered for the
same hash. As with nf-mitoreport, registered means done, existing-but-unregistered fails the run, and there is no
force parameter: to redo something, its files and analysis are deleted.

## Considered Options

- **SG hash, as nf-mitoreport and nf-combine use.** For a cohort it adds nothing, since a cohort ID already fixes its
  SGs. For cross-cohort outputs it's wrong: cohorts A and B, and a cohort C made from the SGs of both, have the same
  SG hash, but different models and different calls.
- **Recompute every cohort on every run** under a run-scoped path. Simpler, but every new cohort added to a callset
  would pay again for every old cohort's gCNV model.
- **Write cohort outputs to the run's analysis dataset**, as cpg-flow-gcnv did. Rejected because a later run with a
  different analysis dataset couldn't find them without a Metamist lookup anyway.

## Consequences

- cpg-flow-gcnv registered nothing per cohort. Its cohort VCFs are adopted by a one-off script that registers them at
  their existing paths, with a capture supplied by the operator, since cpg-flow-gcnv didn't record one.
- If a registered cohort VCF was made with a different capture from the one a run asks for, the run fails rather than
  reusing it.
- An SG that is later archived stays in its cohort's VCF.
