"""bin/build_samplesheet.py: Metamist responses -> the run's sheets. The queries are validated against the schema
bundled with the metamist client; responses are hand-built dicts in the shape it returns (conftest), and the existence
check is patched, so storage is never contacted."""

import build_samplesheet
import pytest
from build_samplesheet import (
    COHORTS_QUERY,
    PROJECT_QUERY,
    SamplesheetError,
    Settings,
    build_sheet,
    cohort_hash,
    fetch_cohorts,
    fetch_projects,
    involved_projects,
    parse_captures,
)
from conftest import OTHER, PROJECT, Metamist, cohort, cohort_vcf_analysis, cram_analysis, hash_analysis, project, sg
from metamist.graphql import gql, validate

MASKED = 'gs://refs/masked.fasta'
COUNTS = 'gs://cpg-{dataset}-main/exome/gcnv/{sg_id}.counts.tsv.gz'
MULTICOHORT = 'gs://cpg-ds-main/exome/gcnv/multicohort/{cohort_hash}.vcf.bgz'
DATASET_VCF = 'gs://cpg-{dataset}-main/exome/gcnv/{cohort_hash}/dataset.vcf.bgz'
HASH = cohort_hash(['COH1', 'COH2', 'COH3'])


@pytest.fixture
def present(monkeypatch, metamist) -> set[str]:
    """
    Paths the patched existence check reports as present: the done cohort's VCF, and CPG4's read counts. A test may
    add or remove paths.
    """
    vcf = metamist.cohorts[2]['analyses'][0]['outputs']['path']
    counts = COUNTS.format(dataset=OTHER, sg_id='CPG4')
    found = {vcf, counts, f'{counts}.tbi'}
    monkeypatch.setattr(build_samplesheet, 'exists', lambda path: path in found)
    return found


def settings(metamist: Metamist, access_level: str = 'standard', **captures: str) -> Settings:
    return Settings(
        access_level=access_level,
        dataset=PROJECT,
        captures=metamist.captures | captures,
        aligned_ref_fasta=MASKED,
        counts_path=COUNTS,
        multicohort_path=MULTICOHORT,
        dataset_vcf_path=DATASET_VCF,
    )


def build(metamist: Metamist, access_level: str = 'standard'):
    return build_sheet(metamist.cohort_ids, metamist.cohorts, metamist.projects, settings(metamist, access_level))


def errors(metamist: Metamist, access_level: str = 'standard') -> list[str]:
    with pytest.raises(SamplesheetError) as error:
        build(metamist, access_level)
    return str(error.value).splitlines()


@pytest.mark.parametrize('graphql', [COHORTS_QUERY, PROJECT_QUERY])
def test_queries_match_metamist_schema(graphql):
    assert validate(gql(graphql), use_local_schema=True)


@pytest.mark.usefixtures('present')
def test_each_cohort_to_train_has_a_row_per_sg_and_a_done_cohort_none(metamist):
    sheet = build(metamist)
    assert [(r['cohort_id'], r['sg_id'], r['dataset'], r['cohort_project']) for r in sheet.rows] == [
        ('COH1', 'CPG1', PROJECT, PROJECT),
        ('COH1', 'CPG2', PROJECT, PROJECT),
        ('COH1', 'CPG3', PROJECT, PROJECT),
        ('COH2', 'CPG4', OTHER, OTHER),
        ('COH2', 'CPG5', PROJECT, OTHER),
    ]
    rows = {r['sg_id']: r for r in sheet.rows}
    assert rows['CPG1']['cram'].endswith('data/CPG1.cram')
    assert rows['CPG1']['cram_ref'] == MASKED  # its analysis records no reference
    assert rows['CPG2']['cram_ref'].endswith('data/ref.fasta')
    assert {sg_id: r['counts_exist'] for sg_id, r in rows.items()} == {
        'CPG1': 'false',
        'CPG2': 'false',
        'CPG3': 'false',
        'CPG4': 'true',
        'CPG5': 'false',
    }
    assert {r['capture'] for r in sheet.rows if r['cohort_id'] == 'COH1'} == {metamist.captures['COH1']}

    assert sheet.cohorts == [
        {
            'cohort_id': 'COH1',
            'cohort_project': PROJECT,
            'capture': metamist.captures['COH1'],
            'sg_count': '3',
            'kind': 'train',
            'cohort_vcf': '',
        },
        {
            'cohort_id': 'COH2',
            'cohort_project': OTHER,
            'capture': metamist.captures['COH2'],
            'sg_count': '2',
            'kind': 'train',
            'cohort_vcf': '',
        },
        {
            'cohort_id': 'COH3',
            'cohort_project': PROJECT,
            'capture': metamist.captures['COH3'],
            'sg_count': '2',
            'kind': 'done',
            'cohort_vcf': metamist.cohorts[2]['analyses'][0]['outputs']['path'],
        },
    ]


@pytest.mark.usefixtures('present')
def test_ped_fields_are_cpg_flows(metamist):
    rows = {r['sg_id']: r for r in build(metamist).rows}
    ped = {sg_id: [r[k] for k in ['family', 'father', 'mother', 'sex', 'phenotype']] for sg_id, r in rows.items()}
    assert ped == {
        # its father has no SG, so is 0; its mother is CPG2, by SG ID
        'CPG1': ['11', '0', 'CPG2', '1', '2'],
        'CPG2': ['11', '0', '0', '2', '1'],
        # no pedigree entry: the participant is the family, and everything else unknown
        'CPG3': ['P3', '0', '0', '0', '0'],
        'CPG4': ['14', '0', '0', '1', '0'],
        'CPG5': ['15', '0', '0', '2', '0'],
    }


@pytest.mark.usefixtures('present')
def test_a_parent_in_another_cohort_is_0(metamist):
    # CPG5's mother is CPG1's participant, but CPG1 is in COH1, not COH2
    metamist.projects[PROJECT]['pedigree'].append({**metamist.projects[PROJECT]['pedigree'][2], 'maternal_id': 'P1'})
    metamist.projects[PROJECT]['pedigree'].pop(2)
    rows = {r['sg_id']: r for r in build(metamist).rows}
    assert rows['CPG5']['mother'] == '0'


@pytest.mark.usefixtures('present')
def test_inactive_or_incomplete_cohort_vcfs_dont_make_a_cohort_done(metamist):
    capture = metamist.captures['COH1']
    metamist.cohorts[0]['analyses'] = [
        cohort_vcf_analysis(20, 'gs://b/old.vcf.bgz', capture, active=False),
        cohort_vcf_analysis(21, 'gs://b/failed.vcf.bgz', capture, status='FAILED'),
    ]
    assert [c['kind'] for c in build(metamist).cohorts] == ['train', 'train', 'done']


def test_a_done_cohort_with_a_missing_vcf_or_another_capture_fails_the_run(metamist, present):
    present.clear()
    present.update({COUNTS.format(dataset=OTHER, sg_id='CPG4'), COUNTS.format(dataset=OTHER, sg_id='CPG4') + '.tbi'})
    vcf = metamist.cohorts[2]['analyses'][0]['outputs']['path']
    capture = metamist.captures['COH3']
    metamist.captures['COH3'] = 'gs://captures/other.interval_list'
    assert errors(metamist) == [
        f'COH3: gcnv_cohort_vcf analysis 10 is active, but its VCF is missing: {vcf}. '
        'Delete the rest of its files and the analysis, to train the cohort again',
        f'COH3: its gcnv_cohort_vcf (analysis 10) was made with capture {capture}, '
        'but cohort_captures gives gs://captures/other.interval_list',
    ]


def test_the_cohort_hash_is_nf_combines_formula():
    assert cohort_hash(['COH2', 'COH1']) == cohort_hash(['COH1', 'COH2', 'COH1'])
    assert cohort_hash(['COH1', 'COH2']).endswith('_2')
    assert len(cohort_hash(['COH1']).split('_')[0]) == 38
    # the first 38 hex characters of SHA-256 over COH1COH2
    assert cohort_hash(['COH1', 'COH2']) == '8eaf3745af916cb0fd77ab68208e287c066037_2'


@pytest.mark.usefixtures('present')
def test_one_dataset_row_per_dataset_over_every_cohorts_sgs(metamist):
    sheet = build(metamist)
    assert sheet.datasets == [
        {'dataset': PROJECT, 'sg_ids': 'CPG1,CPG2,CPG3,CPG5,CPG6', 'registered': 'false'},
        {'dataset': OTHER, 'sg_ids': 'CPG4,CPG7', 'registered': 'false'},
    ]
    assert sheet.multicohort == {'cohort_hash': HASH, 'cohorts': 'COH1,COH2,COH3', 'registered': 'false', 'vcf': ''}


def test_registered_cross_cohort_outputs_are_flagged_by_their_cohort_hash(metamist, present):
    multicohort = MULTICOHORT.format(cohort_hash=HASH)
    present.add(multicohort)
    metamist.projects[PROJECT]['analyses'] = [
        hash_analysis(1, 'cnv', HASH, multicohort),
        hash_analysis(2, 'single_dataset_cnv', cohort_hash(['COH1'])),  # another cohort set's
    ]
    metamist.projects[OTHER]['analyses'] = [hash_analysis(3, 'single_dataset_cnv', HASH)]
    sheet = build(metamist)
    assert [(d['dataset'], d['registered']) for d in sheet.datasets] == [(PROJECT, 'false'), (OTHER, 'true')]
    assert sheet.multicohort['registered'] == 'true'
    assert sheet.multicohort['vcf'] == multicohort


def test_unregistered_cross_cohort_files_fail_the_run(metamist, present):
    multicohort = MULTICOHORT.format(cohort_hash=HASH)
    dataset_vcf = DATASET_VCF.format(dataset=OTHER, cohort_hash=HASH)
    present.update({multicohort, dataset_vcf})
    # a cnv of cpg-flow-gcnv's carries no cohort_hash, so doesn't count
    metamist.projects[PROJECT]['analyses'] = [{'id': 1, 'type': 'cnv', 'outputs': {'path': multicohort}, 'meta': {}}]
    assert errors(metamist) == [
        f'{OTHER}: {dataset_vcf} exists, but has no active analysis carrying cohort_hash {HASH}. '
        'Register it or delete it, then run again',
        f'{PROJECT}: {multicohort} exists, but has no active analysis carrying cohort_hash {HASH}. '
        'Register it or delete it, then run again',
    ]


@pytest.mark.usefixtures('present')
def test_a_registered_multicohort_vcf_that_is_missing_fails_the_run(metamist):
    metamist.projects[PROJECT]['analyses'] = [hash_analysis(7, 'cnv', HASH, 'gs://b/gone.vcf.bgz')]
    assert errors(metamist) == [
        f'{PROJECT}: cnv analysis 7 for cohort_hash {HASH} is active, but its VCF is missing: gs://b/gone.vcf.bgz. '
        'Delete the rest of its files and the analysis, to make it again',
    ]


def test_half_of_an_sgs_read_counts_fails_the_run(metamist, present):
    counts = COUNTS.format(dataset=OTHER, sg_id='CPG4')
    present.discard(counts)
    assert errors(metamist) == [
        f'CPG4: {counts}.tbi exists without its pair (counts and .tbi). Delete it, then run again',
    ]


@pytest.mark.usefixtures('present')
def test_every_cohort_and_sg_problem_is_reported_together(metamist):
    coh1, coh2, coh3 = metamist.cohorts
    coh1['sequencingGroups'][0]['analyses'] = []  # CPG1: no CRAM
    coh1['sequencingGroups'][1]['type'] = 'genome'  # CPG2
    coh2['sequencingGroups'][1]['technology'] = 'long-read'  # CPG5
    coh3['sequencingGroups'].append(sg('CPG3'))  # shares CPG3 with COH1
    metamist.cohorts.extend(
        [cohort('COH4', []), cohort('COH5', [sg('CPG8')], status='archived'), cohort('COH6', [sg('CPG9')])],
    )
    metamist.cohort_ids += ['COH4', 'COH5', 'COH6', 'COH7']
    metamist.captures |= {'COH4': 'a', 'COH5': 'a'}
    assert errors(metamist) == [
        "Unusable cohorts - missing or not visible to this run: ['COH7'], inactive: ['COH5'], empty: ['COH4']",
        'COH6: not in cohort_captures, so its capture is unknown',
        "Cohorts COH1 and COH3 share SGs: ['CPG3']",
        'CPG2: a short-read genome in cohort COH1. gCNV cohorts must be short-read exomes, and a cohort VCF holds '
        'every SG of its cohort',
        'CPG1: no active, completed cram analysis, in cohort COH1',
        'CPG5: a long-read exome in cohort COH2. gCNV cohorts must be short-read exomes, and a cohort VCF holds '
        'every SG of its cohort',
    ]


@pytest.mark.usefixtures('present')
def test_test_projects_fail_a_production_run_and_vice_versa(metamist):
    metamist.cohorts[1]['project']['name'] = 'other-test'
    metamist.cohorts[0]['sequencingGroups'][2]['sample']['project']['name'] = 'ds-test'
    metamist.projects['ds-test'] = project()
    assert errors(metamist) == [
        'COH2: project other-test does not match access level standard',
        'CPG3: project ds-test does not match access level standard',
    ]


def test_test_projects_give_their_dataset_without_the_suffix(metamist, present):
    for c in metamist.cohorts:
        c['project']['name'] += '-test'
        for s in c['sequencingGroups']:
            s['sample']['project']['name'] += '-test'
    metamist.projects = {f'{name}-test': p for name, p in metamist.projects.items()}
    counts = COUNTS.format(dataset=OTHER, sg_id='CPG4')
    present.update({counts, f'{counts}.tbi'})
    sheet = build(metamist, access_level='test')
    assert {r['cohort_project'] for r in sheet.cohorts} == {PROJECT, OTHER}
    assert {r['dataset'] for r in sheet.rows} == {PROJECT, OTHER}
    assert [d['dataset'] for d in sheet.datasets] == [PROJECT, OTHER]


def test_involved_projects_need_pedigrees_for_sgs_only(metamist):
    assert involved_projects(metamist.cohorts, settings(metamist)) == {PROJECT: True, OTHER: True}
    analysis_only = Settings('test', 'third', {}, MASKED, COUNTS, MULTICOHORT, DATASET_VCF)
    assert involved_projects(metamist.cohorts, analysis_only) == {PROJECT: True, OTHER: True, 'third-test': False}


def test_fetching_queries_cohorts_then_each_project(monkeypatch):
    calls = []

    def fake_query(_query, variables):
        calls.append(variables)
        if 'cohorts' in variables:
            return {'cohorts': [cohort('COH1', [sg('CPG1', [cram_analysis(1, 'gs://b/CPG1.cram')])])]}
        return {'project': project()}

    monkeypatch.setattr(build_samplesheet, 'query', fake_query)
    assert [c['id'] for c in fetch_cohorts(['COH1'])] == ['COH1']
    assert fetch_projects({OTHER: False, PROJECT: True}) == {PROJECT: project(), OTHER: project()}
    assert calls == [
        {'cohorts': ['COH1']},
        {'project': PROJECT, 'pedigree': True},
        {'project': OTHER, 'pedigree': False},
    ]


def test_captures_are_cohort_uri_pairs():
    assert parse_captures(['COH1=gs://a/b.interval_list', 'COH2=/x=y']) == {
        'COH1': 'gs://a/b.interval_list',
        'COH2': '/x=y',
    }
    with pytest.raises(SamplesheetError, match='COHORT=capture pairs'):
        parse_captures(['COH1'])
