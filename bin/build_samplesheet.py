#!/usr/bin/env python3

"""
Build the gCNV run's sheets from a list of Metamist cohorts: one row per SG of each cohort to train, one row per
cohort, one row per dataset, and the multi-cohort VCF's row.

Run by the BUILD_SAMPLESHEET process at the start of main.nf (docs/DESIGN.md, "Sample sheet"):
- one query covers the cohorts (each with its project and analyses) and their SGs (each with its project, participant
  and cram analyses). A second, per involved project, fetches its pedigree and its cnv and single_dataset_cnv
  analyses: Metamist's GraphQL has no parents on a participant, only in a project's pedigree
- these fail the run, and are reported together: a cohort that's missing (or not visible to this run), inactive or
  empty, or not in --cohort-captures; two cohorts sharing an SG; a cohort or SG whose project's -test suffix doesn't
  match the access level; an SG that isn't a short-read exome; an SG of a cohort to train without a CRAM
- done: a cohort with an active, completed gcnv_cohort_vcf. Its VCF must exist, and its meta.capture must be the
  cohort's capture. Its SGs aren't in the sample sheet
- train: every other cohort. Each of its SGs gets a row with its CRAM (the highest analysis ID wins), the reference
  the CRAM was written against (meta.ref_fasta, or --aligned-ref-fasta), whether its read counts exist (counts and
  .tbi together, or neither), and its PED fields as cpg-flow's get_ped_dict makes them
- the cohort hash is nf-combine's formula over the run's cohort IDs. datasets.tsv says, for each dataset of an SG in
  any cohort, whether a single_dataset_cnv with that cohort_hash is registered; multicohort.tsv whether a cnv with it
  is, in the analysis dataset. A file at either's hash path without an analysis fails the run

cohort_project and dataset are dataset names, without any -test suffix. The output paths come from main.nf as
templates, so they're worked out in one place.

    build_samplesheet.py --access-level standard --dataset ds --cohorts COH1 COH2 \\
        --cohort-captures COH1=gs://.../a.interval_list COH2=gs://.../b.interval_list \\
        --aligned-ref-fasta gs://.../masked.fasta \\
        --counts-path 'gs://cpg-{dataset}-main/exome/gcnv/{sg_id}.counts.tsv.gz' \\
        --multicohort-path 'gs://cpg-ds-main/exome/gcnv/multicohort/{cohort_hash}.vcf.bgz' \\
        --dataset-vcf-path 'gs://cpg-{dataset}-main/exome/gcnv/{cohort_hash}/dataset.vcf.bgz'
"""

import csv
import hashlib
import logging
from argparse import ArgumentParser, Namespace
from dataclasses import dataclass, field
from itertools import combinations
from pathlib import Path

from cpg_utils.existence_checks import exists as cached_exists
from metamist.graphql import gql, query

logger = logging.getLogger(__name__)

COLUMNS = [
    'cohort_id',
    'cohort_project',
    'capture',
    'sg_id',
    'dataset',
    'cram',
    'cram_ref',
    'counts_exist',
    'family',
    'father',
    'mother',
    'sex',
    'phenotype',
]
COHORT_COLUMNS = ['cohort_id', 'cohort_project', 'capture', 'kind', 'sg_count', 'cohort_vcf']
DATASET_COLUMNS = ['dataset', 'sg_ids', 'registered']
MULTICOHORT_COLUMNS = ['cohort_hash', 'cohorts', 'registered', 'vcf']
ACCESS_LEVELS = {'full', 'standard', 'test'}

COHORTS_QUERY = """
query BuildGcnvSamplesheet($cohorts: [String!]!) {
    cohorts(id: {in_: $cohorts}) {
        id
        status
        project {
            name
        }
        analyses {
            id
            type
            status
            active
            outputs
            meta
        }
        sequencingGroups {
            id
            type
            technology
            sample {
                project {
                    name
                }
                participant {
                    externalId
                }
            }
            analyses(type: {eq: "cram"}, status: {eq: COMPLETED}, active: {eq: true}) {
                id
                type
                outputs
                meta
            }
        }
    }
}
"""

# pedigree rows are keyed by participant external ID; family IDs are left internal, as cpg-flow reads them
PROJECT_QUERY = """
query GcnvProject($project: String!, $pedigree: Boolean!) {
    project(name: $project) {
        pedigree(replaceWithFamilyExternalIds: false) @include(if: $pedigree)
        analyses(type: {in_: ["cnv", "single_dataset_cnv"]}, status: {eq: COMPLETED}, active: {eq: true}) {
            id
            type
            outputs
            meta
        }
    }
}
"""


def exists(path: str) -> bool:
    """
    cpg_utils' directory-cached check, as nf-combine uses. A folder that doesn't exist holds nothing: in GCS it lists
    as empty, and locally it raises, which cpg_utils would log as an error.
    """
    try:
        return cached_exists(path, verbose=False)
    except FileNotFoundError:
        return False


class SamplesheetError(Exception):
    """Invalid cohorts, or SGs and outputs in a state the run can't carry on from."""


@dataclass(frozen=True)
class Settings:
    """
    The run's settings. The paths are templates: counts_path with {dataset} and {sg_id}, multicohort_path with
    {cohort_hash}, and dataset_vcf_path with {dataset} and {cohort_hash}.
    """

    access_level: str
    dataset: str
    captures: dict[str, str]
    aligned_ref_fasta: str
    counts_path: str
    multicohort_path: str
    dataset_vcf_path: str

    def project(self, dataset: str) -> str:
        """A dataset's Metamist project at this access level."""
        return f'{dataset}-test' if self.access_level == 'test' else dataset

    def matches(self, project: str) -> bool:
        """A test run must never publish to a -main bucket, nor a full run to a -test one."""
        return project.endswith('-test') == (self.access_level == 'test')


@dataclass
class Sheet:
    """The sample sheet rows, and the cohort, dataset and multi-cohort rows."""

    rows: list[dict] = field(default_factory=list)
    cohorts: list[dict] = field(default_factory=list)
    datasets: list[dict] = field(default_factory=list)
    multicohort: dict = field(default_factory=dict)


def fetch_cohorts(cohort_ids: list[str]) -> list[dict]:
    """The cohorts, with their analyses and SGs, as Metamist returns them. Checked by build_sheet."""
    return query(gql(COHORTS_QUERY), variables={'cohorts': cohort_ids})['cohorts']


def involved_projects(cohorts: list[dict], settings: Settings) -> dict[str, bool]:
    """
    Each Metamist project whose pedigree or analyses the sheet needs -> whether its pedigree is needed: every SG's
    project (pedigree, single_dataset_cnv), and the analysis dataset's (cnv).
    """
    projects = {sg['sample']['project']['name']: True for cohort in cohorts for sg in cohort['sequencingGroups']}
    projects.setdefault(settings.project(settings.dataset), False)
    return projects


def fetch_projects(projects: dict[str, bool]) -> dict[str, dict]:
    """Each project's pedigree (if asked for) and analyses."""
    return {
        name: query(gql(PROJECT_QUERY), variables={'project': name, 'pedigree': pedigree})['project']
        for name, pedigree in sorted(projects.items())
    }


def primary_path(analysis: dict) -> str:
    """An analysis's outputs.path, or '' for one without a file."""
    outputs = analysis.get('outputs')
    return (outputs.get('path') or '') if isinstance(outputs, dict) else ''


def latest(analyses: list[dict], analysis_type: str) -> dict | None:
    """The active, completed analysis of this type with the highest ID that has a file, if any."""
    found = [
        a
        for a in analyses
        if a['type'] == analysis_type
        and a.get('active', True)
        and a.get('status', 'COMPLETED') == 'COMPLETED'
        and primary_path(a)
    ]
    return max(found, key=lambda a: a['id']) if found else None


def cohort_hash(cohort_ids: list[str]) -> str:
    """nf-combine's formula: the first 38 hex characters of the SHA-256 of the sorted IDs, joined, then _<count>."""
    ids = sorted(set(cohort_ids))
    return f'{hashlib.sha256("".join(ids).encode()).hexdigest()[:38]}_{len(ids)}'


def check_cohorts(cohort_ids: list[str], cohorts: list[dict], settings: Settings) -> list[str]:
    """Every problem with the cohorts themselves: unusable, uncaptured, overlapping or of the wrong access level."""
    errors = []
    missing = sorted(set(cohort_ids) - {cohort['id'] for cohort in cohorts})
    inactive = sorted(cohort['id'] for cohort in cohorts if cohort['status'] != 'active')
    empty = sorted(cohort['id'] for cohort in cohorts if not cohort['sequencingGroups'])
    if missing or inactive or empty:
        errors.append(
            f'Unusable cohorts - missing or not visible to this run: {missing}, inactive: {inactive}, empty: {empty}',
        )
    for cohort in cohorts:
        if cohort['id'] not in settings.captures:
            errors.append(f'{cohort["id"]}: not in cohort_captures, so its capture is unknown')
        project = cohort['project']['name']
        if not settings.matches(project):
            errors.append(f'{cohort["id"]}: project {project} does not match access level {settings.access_level}')
    sgs = {cohort['id']: {sg['id'] for sg in cohort['sequencingGroups']} for cohort in cohorts}
    for first, second in combinations(sorted(sgs), 2):
        if shared := sgs[first] & sgs[second]:
            errors.append(f'Cohorts {first} and {second} share SGs: {sorted(shared)}')
    return errors


def check_sg(sg: dict, cohort_id: str, settings: Settings) -> list[str]:
    """An SG's problems in any cohort: a project of the wrong access level, or not a short-read exome."""
    errors = []
    project = sg['sample']['project']['name']
    if not settings.matches(project):
        errors.append(f'{sg["id"]}: project {project} does not match access level {settings.access_level}')
    if sg['technology'] != 'short-read' or sg['type'] != 'exome':
        errors.append(
            f'{sg["id"]}: a {sg["technology"]} {sg["type"]} in cohort {cohort_id}. gCNV cohorts must be short-read '
            'exomes, and a cohort VCF holds every SG of its cohort',
        )
    return errors


def participant_of(sg: dict) -> str:
    return (sg['sample'].get('participant') or {}).get('externalId') or ''


def ped_fields(sg: dict, pedigree: dict[str, dict], sg_by_participant: dict[str, str]) -> dict:
    """
    An SG's PED fields, as cpg-flow's get_ped_dict makes them: the SG ID is the individual, the participant (or the
    SG, without one) the family when there's none, and a parent who isn't an SG in the same cohort is 0. Sex and
    phenotype come from the pedigree, and are 0 for a participant without an entry.
    """
    participant = participant_of(sg)
    entry = pedigree.get(participant) or {}
    sex = str(entry.get('sex') or 0)
    return {
        'family': str(entry.get('family_id') or participant or sg['id']),
        'father': sg_by_participant.get(str(entry.get('paternal_id') or ''), '0'),
        'mother': sg_by_participant.get(str(entry.get('maternal_id') or ''), '0'),
        'sex': sex if sex in {'1', '2'} else '0',
        'phenotype': str(entry.get('affected') or '0'),
    }


def train_rows(cohort: dict, projects: dict[str, dict], settings: Settings, errors: list[str]) -> list[dict]:
    """
    One row per SG of a cohort to train, in SG ID order. An SG without a CRAM, or with only half of its read counts,
    is an error.
    """
    sgs = sorted(cohort['sequencingGroups'], key=lambda sg: sg['id'])
    sg_by_participant = {participant_of(sg): sg['id'] for sg in sgs if participant_of(sg)}
    rows = []
    for sg in sgs:
        project = sg['sample']['project']['name']
        dataset = project.removesuffix('-test')
        cram = latest(sg['analyses'], 'cram')
        if cram is None:
            errors.append(f'{sg["id"]}: no active, completed cram analysis, in cohort {cohort["id"]}')
            continue
        counts = settings.counts_path.format(dataset=dataset, sg_id=sg['id'])
        pair = [counts, f'{counts}.tbi']
        present = [path for path in pair if exists(path)]
        if present and present != pair:
            errors.append(
                f'{sg["id"]}: {present[0]} exists without its pair (counts and .tbi). Delete it, then run again',
            )
        pedigree = {str(entry['individual_id']): entry for entry in projects[project].get('pedigree') or []}
        rows.append(
            {
                'cohort_id': cohort['id'],
                'cohort_project': cohort['project']['name'].removesuffix('-test'),
                'capture': settings.captures[cohort['id']],
                'sg_id': sg['id'],
                'dataset': dataset,
                'cram': primary_path(cram),
                # recorded by nf-align; CRAMs made before it were written against aligned_ref_fasta
                'cram_ref': (cram.get('meta') or {}).get('ref_fasta') or settings.aligned_ref_fasta,
                'counts_exist': str(present == pair).lower(),
            }
            | ped_fields(sg, pedigree, sg_by_participant),
        )
    return rows


def done_vcf(cohort: dict, analysis: dict, settings: Settings, errors: list[str]) -> str:
    """A done cohort's registered VCF, checked to exist and to have been made with the cohort's capture."""
    vcf = primary_path(analysis)
    if not exists(vcf):
        errors.append(
            f'{cohort["id"]}: gcnv_cohort_vcf analysis {analysis["id"]} is active, but its VCF is missing: {vcf}. '
            'Delete the rest of its files and the analysis, to train the cohort again',
        )
    capture = (analysis.get('meta') or {}).get('capture')
    if capture != settings.captures[cohort['id']]:
        errors.append(
            f'{cohort["id"]}: its gcnv_cohort_vcf (analysis {analysis["id"]}) was made with capture {capture}, but '
            f'cohort_captures gives {settings.captures[cohort["id"]]}',
        )
    return vcf


def registered(analyses: list[dict], analysis_type: str, hash_value: str) -> dict | None:
    """The latest analysis of this type carrying this cohort_hash in its meta, if any."""
    return latest([a for a in analyses if (a.get('meta') or {}).get('cohort_hash') == hash_value], analysis_type)


def unregistered_file(path: str, what: str, hash_value: str) -> str:
    return (
        f'{what}: {path} exists, but has no active analysis carrying cohort_hash {hash_value}. '
        'Register it or delete it, then run again'
    )


def build_sheet(
    cohort_ids: list[str],
    cohorts: list[dict],
    projects: dict[str, dict],
    settings: Settings,
) -> Sheet:
    """
    The rows for every cohort and SG, and every dataset, from the cohorts as Metamist returned them and each
    involved project (involved_projects()). Reports every problem at once.
    """
    errors = check_cohorts(cohort_ids, cohorts, settings)
    sheet = Sheet()
    sgs_by_dataset: dict[str, list[str]] = {}
    usable = [
        cohort
        for cohort in sorted(cohorts, key=lambda c: c['id'])
        if cohort['status'] == 'active' and cohort['sequencingGroups'] and cohort['id'] in settings.captures
    ]
    for cohort in usable:
        for sg in cohort['sequencingGroups']:
            errors.extend(check_sg(sg, cohort['id'], settings))
            sgs_by_dataset.setdefault(sg['sample']['project']['name'].removesuffix('-test'), []).append(sg['id'])
        row = {
            'cohort_id': cohort['id'],
            'cohort_project': cohort['project']['name'].removesuffix('-test'),
            'capture': settings.captures[cohort['id']],
            'sg_count': str(len(cohort['sequencingGroups'])),
        }
        if analysis := latest(cohort['analyses'], 'gcnv_cohort_vcf'):
            sheet.cohorts.append(row | {'kind': 'done', 'cohort_vcf': done_vcf(cohort, analysis, settings, errors)})
        else:
            sheet.cohorts.append(row | {'kind': 'train', 'cohort_vcf': ''})
            sheet.rows.extend(train_rows(cohort, projects, settings, errors))

    hash_value = cohort_hash(cohort_ids)
    for dataset, sg_ids in sorted(sgs_by_dataset.items()):
        # an SG of the wrong access level has already failed the run, and its project's analyses weren't fetched
        analyses = projects.get(settings.project(dataset), {}).get('analyses') or []
        found = registered(analyses, 'single_dataset_cnv', hash_value)
        path = settings.dataset_vcf_path.format(dataset=dataset, cohort_hash=hash_value)
        if not found and exists(path):
            errors.append(unregistered_file(path, dataset, hash_value))
        sheet.datasets.append(
            {'dataset': dataset, 'sg_ids': ','.join(sorted(sg_ids)), 'registered': str(bool(found)).lower()},
        )

    found = registered(projects[settings.project(settings.dataset)].get('analyses') or [], 'cnv', hash_value)
    path = settings.multicohort_path.format(cohort_hash=hash_value)
    if found and not exists(primary_path(found)):
        errors.append(
            f'{settings.dataset}: cnv analysis {found["id"]} for cohort_hash {hash_value} is active, but its VCF is '
            f'missing: {primary_path(found)}. Delete the rest of its files and the analysis, to make it again',
        )
    elif not found and exists(path):
        errors.append(unregistered_file(path, settings.dataset, hash_value))
    sheet.multicohort = {
        'cohort_hash': hash_value,
        'cohorts': ','.join(sorted(set(cohort_ids))),
        'registered': str(bool(found)).lower(),
        'vcf': primary_path(found) if found else '',
    }

    if errors:
        raise SamplesheetError('\n'.join(errors))
    return sheet


def write_tsv(rows: list[dict], columns: list[str], path: str | Path) -> None:
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, columns, delimiter='\t', restval='')
        writer.writeheader()
        writer.writerows(rows)


def parse_captures(pairs: list[str]) -> dict[str, str]:
    """COH1=uri pairs -> {cohort: capture}."""
    captures = {}
    for pair in pairs:
        cohort_id, sep, capture = pair.partition('=')
        if not sep or not cohort_id or not capture:
            raise SamplesheetError(f'--cohort-captures takes COHORT=capture pairs, got {pair!r}')
        captures[cohort_id] = capture
    return captures


def main(args: Namespace) -> None:
    settings = Settings(
        access_level=args.access_level,
        dataset=args.dataset,
        captures=parse_captures(args.cohort_captures),
        aligned_ref_fasta=args.aligned_ref_fasta,
        counts_path=args.counts_path,
        multicohort_path=args.multicohort_path,
        dataset_vcf_path=args.dataset_vcf_path,
    )
    cohort_ids = sorted(set(args.cohorts))
    cohorts = fetch_cohorts(cohort_ids)
    projects = fetch_projects(involved_projects(cohorts, settings))
    sheet = build_sheet(cohort_ids, cohorts, projects, settings)
    write_tsv(sheet.rows, COLUMNS, 'samplesheet.tsv')
    write_tsv(sheet.cohorts, COHORT_COLUMNS, 'cohorts.tsv')
    write_tsv(sheet.datasets, DATASET_COLUMNS, 'datasets.tsv')
    write_tsv([sheet.multicohort], MULTICOHORT_COLUMNS, 'multicohort.tsv')
    n_done = sum(row['kind'] == 'done' for row in sheet.cohorts)
    logger.info(
        f'access level {args.access_level}: {len(sheet.cohorts)} cohort(s), {len(sheet.cohorts) - n_done} to train '
        f'({len(sheet.rows)} SGs), {n_done} already done; cohort hash {sheet.multicohort["cohort_hash"]}',
    )


if __name__ == '__main__':
    logging.basicConfig(level=logging.INFO, format='%(levelname)s %(message)s')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--access-level', required=True, choices=sorted(ACCESS_LEVELS))
    parser.add_argument('--dataset', required=True, help='the analysis dataset')
    parser.add_argument('--cohorts', required=True, nargs='+', help='Metamist cohort IDs')
    parser.add_argument('--cohort-captures', required=True, nargs='+', help='COHORT=capture interval list pairs')
    parser.add_argument(
        '--aligned-ref-fasta',
        required=True,
        help="the reference of a CRAM whose analysis doesn't record one",
    )
    parser.add_argument('--counts-path', required=True, help='template, with {dataset} and {sg_id}')
    parser.add_argument('--multicohort-path', required=True, help='template, with {cohort_hash}')
    parser.add_argument('--dataset-vcf-path', required=True, help='template, with {dataset} and {cohort_hash}')
    main(parser.parse_args())
