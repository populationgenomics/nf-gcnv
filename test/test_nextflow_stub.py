"""Offline `nextflow run -stub` checks of main.nf's wiring: per-cohort calling and its published layout, reused read
counts and cohort VCFs, trimming aneuploid SGs, hierarchical joint segmentation, the two merges, the dataset split,
registration, dropping a failed cohort and holding back the cross-cohort outputs, the run-records and pre-flight checks
and -resume, the test access level and invalid params. The cohorts span two datasets (conftest.metamist), and the
sheets the stub hands over are built from them by build_samplesheet.build_sheet. Placeholder files stand in for data.
Skipped when nextflow isn't on PATH."""

import csv
import shutil
import subprocess
from pathlib import Path

import pytest
from build_samplesheet import (
    COHORT_COLUMNS,
    COLUMNS,
    DATASET_COLUMNS,
    MULTICOHORT_COLUMNS,
    Settings,
    build_sheet,
    cohort_hash,
    write_tsv,
)
from conftest import OTHER, PROJECT, touch

pytestmark = pytest.mark.skipif(shutil.which('nextflow') is None, reason='nextflow not installed')

MAIN_NF = Path(__file__).parents[1] / 'main.nf'
# conftest.metamist: COH1 (ds) and COH2 (other) to train, COH3 (ds) done
SGS = {'COH1': ['CPG1', 'CPG2', 'CPG3'], 'COH2': ['CPG4', 'CPG5']}
NEW = {sg_id for sg_ids in SGS.values() for sg_id in sg_ids}
COHORT_DATASET = {'COH1': PROJECT, 'COH2': OTHER, 'COH3': PROJECT}
SG_DATASET = {'CPG1': PROJECT, 'CPG2': PROJECT, 'CPG3': PROJECT, 'CPG4': OTHER, 'CPG5': PROJECT}
DATASET_SGS = {PROJECT: ['CPG1', 'CPG2', 'CPG3', 'CPG5', 'CPG6'], OTHER: ['CPG4', 'CPG7']}
HASH = cohort_hash(['COH1', 'COH2', 'COH3'])
SHARDS = 10
PER_SG_FILES = ['intervals.vcf.gz', 'intervals.vcf.gz.tbi', 'segments.vcf.gz', 'segments.vcf.gz.tbi', 'ratios.tsv']


def read_tsv(path: Path) -> list[dict]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def gcnv_dir(out: Path, ds: str) -> Path:
    return out / ds / 'exome' / 'gcnv'


def cohort_dir(out: Path, cohort_id: str) -> Path:
    return gcnv_dir(out, COHORT_DATASET[cohort_id]) / cohort_id


def multicohort_vcf(out: Path) -> Path:
    return gcnv_dir(out, PROJECT) / 'multicohort' / f'{HASH}.vcf.bgz'


def dataset_vcf(out: Path, ds: str) -> Path:
    return gcnv_dir(out, ds) / HASH / 'dataset.vcf.bgz'


def run_dir(out: Path, ar_guid: str = 'local-test') -> Path:
    return out / PROJECT / 'gcnv_samplesheets' / ar_guid


def sg_files(sg_id: str) -> set[str]:
    return {f'{sg_id}.{name}' for name in [*PER_SG_FILES, 'qc_status.txt']}


@pytest.fixture
def run(tmp_path, metamist):
    """
    Run main.nf in stub mode over conftest's cohorts, with PROJECT as the analysis dataset; returns (result,
    output_root, trace rows). BUILD_SAMPLESHEET's stub hands over the sheets in sheet/, which a test may edit before
    its first run. INFER_SEX_PEDIGREE's stub treats CPG2 as detected aneuploid; --aneuploid_samples names CPG4.
    """
    out = tmp_path / 'results'
    data = tmp_path / 'data'
    settings = Settings(
        access_level='standard',
        dataset=PROJECT,
        captures=metamist.captures,
        aligned_ref_fasta=str(data / 'masked.fasta'),
        counts_path=f'{out}/{{dataset}}/exome/gcnv/{{sg_id}}.counts.tsv.gz',
        multicohort_path=f'{out}/{PROJECT}/exome/gcnv/multicohort/{{cohort_hash}}.vcf.bgz',
        dataset_vcf_path=f'{out}/{{dataset}}/exome/gcnv/{{cohort_hash}}/dataset.vcf.bgz',
    )
    sheet = build_sheet(metamist.cohort_ids, metamist.cohorts, metamist.projects, settings)
    sheet_dir = tmp_path / 'sheet'
    sheet_dir.mkdir()
    write_tsv(sheet.rows, COLUMNS, sheet_dir / 'samplesheet.tsv')
    write_tsv(sheet.cohorts, COHORT_COLUMNS, sheet_dir / 'cohorts.tsv')
    write_tsv(sheet.datasets, DATASET_COLUMNS, sheet_dir / 'datasets.tsv')
    write_tsv([sheet.multicohort], MULTICOHORT_COLUMNS, sheet_dir / 'multicohort.tsv')

    captures = ', '.join(f"'{cohort_id}': '{capture}'" for cohort_id, capture in metamist.captures.items())
    config = tmp_path / 'run.config'
    config.write_text(
        f'params.cohort_captures = [{captures}]\n'
        "params.aneuploid_samples = ['CPG4']\n"
        'process {\n'
        f"    withName: 'BUILD_SAMPLESHEET' {{ ext.stub_samplesheet = '{sheet_dir}' }}\n"
        "    withName: 'INFER_SEX_PEDIGREE' { ext.stub_aneuploid = ['CPG2'] }\n"
        '}\n',
    )
    priors = touch(tmp_path / 'refs' / 'priors.tsv')

    def _run(*args: str, ar_guid: str = 'local-test'):
        trace = tmp_path / 'trace.txt'
        trace.unlink(missing_ok=True)
        result = subprocess.run(
            [
                'nextflow', 'run', str(MAIN_NF), '-stub', '-profile', 'test',
                '-with-trace', str(trace),
                '-c', str(config),
                '--cohorts', 'COH1,COH2,COH3',
                '--output_root', str(out),
                '--dataset', PROJECT,
                '--arGuid', ar_guid,
                '--ref_fasta', str(data / 'masked.fasta'),
                '--aligned_ref_fasta', str(data / 'masked.fasta'),
                '--contig_ploidy_priors', priors,
                *args,
            ],
            cwd=tmp_path,
            capture_output=True,
            text=True,
            check=False,
        )  # fmt: skip
        tasks = read_tsv(trace) if trace.exists() else []
        return result, out, tasks

    return _run


def process_of(task: dict) -> str:
    """A trace row's process, with its subworkflows: 'GCNV:MERGE_COHORT:INDEX_VCF (COH1)' -> its first part."""
    return task['name'].split(' ')[0]


def short(task: dict) -> str:
    """A trace row's process, without its subworkflows: 'GCNV:TRIM_SEX_CHROMOSOMES (CPG2)' -> 'TRIM_SEX_CHROMOSOMES'."""
    return process_of(task).split(':')[-1]


def tags(tasks: list[dict], process: str) -> set[str]:
    """Tags of the trace's tasks of one process (matched without subworkflows, or as given with them)."""
    return {
        t['name'].split('(', 1)[1].rstrip(')')
        for t in tasks
        if process in {short(t), process_of(t)} and t['status'] in {'COMPLETED', 'CACHED'}
    }


def completed(tasks: list[dict]) -> set[str]:
    """Names of the tasks that ran, other than building the sample sheet, which every new run does first."""
    return {t['name'] for t in tasks if t['status'] == 'COMPLETED' and t['name'] != 'BUILD_SAMPLESHEET (standard)'}


def task_dir(tasks: list[dict], tmp_path: Path, name: str) -> Path:
    """The work dir of the task with this name, e.g. 'REGISTER_COHORT_VCF (COH1)'."""
    workdir = next(t for t in tasks if t['name'] == name)['hash']
    return next((tmp_path / 'work').glob(f'{workdir}*'))


def command(tasks: list[dict], tmp_path: Path, name: str) -> str:
    """What a stub registration task echoed: its metamist_registration arguments, after --dry."""
    return (task_dir(tasks, tmp_path, name) / '.command.out').read_text().split('--dry ')[1].rstrip()


def inject(tmp_path: Path, name: str, selectors: dict[str, str]) -> str:
    """A config failing tasks from beforeScript, as a stub never fails: {process: Groovy condition on meta}."""
    config = tmp_path / name
    lines = [
        f"    withName: '{p}' {{ beforeScript = {{ {cond} ? 'exit 1' : 'true' }} }}" for p, cond in selectors.items()
    ]
    config.write_text('process {\n' + '\n'.join(lines) + '\n}\n')
    return str(config)


def edit(tmp_path: Path, name: str, columns: list[str], **changes: dict[str, str]) -> None:
    """Change fields of a sheet's rows, by their first column, e.g. ds={'registered': 'true'}."""
    path = tmp_path / 'sheet' / name
    rows = read_tsv(path)
    for row in rows:
        row.update(changes.get(row[columns[0]], {}))
    write_tsv(rows, columns, path)


def console(result) -> str:
    # log.error goes to stderr, or to stdout when nextflow detects an AI agent (e.g. CLAUDECODE is set)
    return result.stdout + result.stderr


def test_cohorts_to_train_are_called_and_published_to_their_own_project(run, tmp_path):
    result, out, tasks = run()
    assert result.returncode == 0, console(result)

    # one interval preparation per capture of a cohort to train, and read counts only where none exist
    assert tags(tasks, 'PREPARE_INTERVALS') == {'capture_a.interval_list', 'capture_b.interval_list'}
    assert tags(tasks, 'COLLECT_READ_COUNTS') == NEW - {'CPG4'}
    for process in ['DETERMINE_PLOIDY', 'INFER_SEX_PEDIGREE']:
        assert tags(tasks, process) == {'COH1', 'COH2'}, process
    assert len(tags(tasks, 'GERMLINE_CNV')) == 2 * SHARDS
    assert tags(tasks, 'POSTPROCESS_CALLS') == NEW
    assert tags(tasks, 'RECALCULATE_QUALITY') == NEW
    assert tags(tasks, 'GCNV:MERGE_COHORT:INDEX_VCF') == {'COH1', 'COH2'}
    assert not task_names_for(tasks, 'COH3')  # the done cohort

    # each new SG's read counts in its own dataset; CPG4's, made earlier, are left alone
    for ds in [PROJECT, OTHER]:
        assert {p.name for p in gcnv_dir(out, ds).glob('*.counts.tsv.gz*')} == {
            f'{sg_id}.counts.tsv.gz{ext}' for sg_id in NEW | {'CPG4'} if SG_DATASET[sg_id] == ds for ext in ['', '.tbi']
        }
    assert (gcnv_dir(out, OTHER) / 'CPG4.counts.tsv.gz').read_text() == ''

    # each cohort's files in its own project, whatever its SGs' datasets
    for cohort_id, sg_ids in SGS.items():
        cohort = cohort_dir(out, cohort_id)
        assert {p.name for p in cohort.iterdir()} == {
            'inferred_sex.ped',
            'aneuploid_sgs.txt',
            'cohort.vcf.bgz',
            'cohort.vcf.bgz.tbi',
            'sg',
        }
        assert {p.name for p in (cohort / 'sg').iterdir()} == {name for sg_id in sg_ids for name in sg_files(sg_id)}
    # the done cohort's VCF (made by conftest) is reused as it is
    assert {p.name for p in cohort_dir(out, 'COH3').iterdir()} == {'cohort.vcf.bgz', 'cohort.vcf.bgz.tbi'}

    # the cross-cohort outputs: the multi-cohort VCF in the analysis dataset, and a CNV VCF per dataset
    assert {p.name for p in multicohort_vcf(out).parent.iterdir()} == {f'{HASH}.vcf.bgz', f'{HASH}.vcf.bgz.tbi'}
    for ds in [PROJECT, OTHER]:
        assert {p.name for p in dataset_vcf(out, ds).parent.iterdir()} == {'dataset.vcf.bgz', 'dataset.vcf.bgz.tbi'}

    # the run records go to the analysis dataset only, as the stub handed them over
    names = {'samplesheet.tsv', 'cohorts.tsv', 'datasets.tsv', 'multicohort.tsv'}
    assert {p.name for p in run_dir(out).iterdir()} == names
    for name in names:
        assert (run_dir(out) / name).read_text() == (tmp_path / 'sheet' / name).read_text()
    assert not (out / OTHER / 'gcnv_samplesheets').exists()


def task_names_for(tasks: list[dict], tag: str) -> set[str]:
    return {t['name'] for t in tasks if f'({tag}' in t['name']}


def test_sgs_are_given_in_sorted_order_with_their_own_references(run, tmp_path):
    result, _out, tasks = run()
    assert result.returncode == 0, console(result)
    # ploidy's --input order is the cohort's sorted SGs, which is each SG's sample index after
    filtered = task_dir(tasks, tmp_path, 'GCNV:DETERMINE_PLOIDY (COH1)') / 'filtered.interval_list'
    assert filtered.read_text().split() == [
        arg for sg_id in SGS['COH1'] for arg in ['--input', f'counts/{sg_id}.counts.tsv.gz']
    ]
    for sg_id, index in [('CPG1', 0), ('CPG3', 2), ('CPG4', 0), ('CPG5', 1)]:
        ratios = task_dir(tasks, tmp_path, f'GCNV:POSTPROCESS_CALLS ({sg_id})') / f'{sg_id}.ratios.tsv'
        assert ratios.read_text().strip() == str(index)
    # every shard, for each SG
    staged = task_dir(tasks, tmp_path, 'GCNV:POSTPROCESS_CALLS (CPG1)') / 'shards'
    assert len(list(staged.iterdir())) == SHARDS
    # CPG2's CRAM analysis records its reference; the others fall back to --aligned_ref_fasta
    for sg_id, ref in [('CPG1', 'masked'), ('CPG2', 'ref')]:
        staged = task_dir(tasks, tmp_path, f'GCNV:COLLECT_READ_COUNTS ({sg_id})') / 'ref'
        assert {p.name for p in staged.iterdir()} == {f'{ref}.fasta', f'{ref}.fasta.fai', f'{ref}.dict'}


def test_the_pedigree_comes_from_the_sample_sheet(run):
    result, out, _tasks = run()
    assert result.returncode == 0, console(result)
    assert (cohort_dir(out, 'COH1') / 'inferred_sex.ped').read_text().splitlines() == [
        '11\tCPG1\t0\tCPG2\t1\t2',
        '11\tCPG2\t0\t0\t2\t1',
        'P3\tCPG3\t0\t0\t0\t0',
    ]


def test_aneuploid_sgs_detected_or_named_are_trimmed_before_joint_segmentation(run, tmp_path):
    result, out, tasks = run()
    assert result.returncode == 0, console(result)
    # CPG2 is detected (the stub stands in for the ploidy calls), CPG4 named in --aneuploid_samples
    assert tags(tasks, 'TRIM_SEX_CHROMOSOMES') == {'CPG2', 'CPG4'}
    assert (cohort_dir(out, 'COH1') / 'aneuploid_sgs.txt').read_text() == 'CPG2\n'
    assert (cohort_dir(out, 'COH2') / 'aneuploid_sgs.txt').read_text() == 'CPG4\n'
    # joint segmentation reads the trimmed VCF for them, and the untrimmed one for the rest, in SG order
    for cohort_id, expected in [
        ('COH1', ['vcfs/CPG1.segments.vcf.gz', 'vcfs/CPG2.segments.vcf.bgz', 'vcfs/CPG3.segments.vcf.gz']),
        ('COH2', ['vcfs/CPG4.segments.vcf.bgz', 'vcfs/CPG5.segments.vcf.gz']),
    ]:
        clustered = task_dir(tasks, tmp_path, f'GCNV:JOINT_SEGMENTATION ({cohort_id} clustered)') / 'clustered.vcf.gz'
        assert clustered.read_text().split() == expected
    # quality is recalculated against the untrimmed intervals VCF
    recalculated = (cohort_dir(out, 'COH1') / 'sg' / 'CPG2.segments.vcf.gz').read_text().split()
    assert recalculated == ['clustered.vcf.gz', 'in/CPG2.intervals.vcf.gz']


def test_a_cohort_larger_than_a_block_is_segmented_in_blocks(run, tmp_path):
    result, _out, tasks = run('--num_samples_per_scatter_block', '2')
    assert result.returncode == 0, console(result)
    assert tags(tasks, 'SEGMENT_BLOCK') == {'COH1 block_0', 'COH1 block_1'}
    block = task_dir(tasks, tmp_path, 'GCNV:SEGMENT_BLOCK (COH1 block_0)') / 'block_0.vcf.gz'
    assert block.read_text().split() == ['vcfs/CPG1.segments.vcf.gz', 'vcfs/CPG2.segments.vcf.bgz']
    clustered = task_dir(tasks, tmp_path, 'GCNV:JOINT_SEGMENTATION (COH1 clustered)') / 'clustered.vcf.gz'
    assert clustered.read_text().split() == ['vcfs/block_0.vcf.gz', 'vcfs/block_1.vcf.gz']
    # COH2 fits in one block
    assert tags(tasks, 'JOINT_SEGMENTATION') == {'COH1 clustered', 'COH2 clustered'}


def test_the_cohort_merge_has_missing_as_reference_and_the_multicohort_merge_doesnt(run):
    result, out, _tasks = run()
    assert result.returncode == 0, console(result)
    # the stub's VCF records the merge, and the VCFs in order: each SG's recalculated segments
    assert (cohort_dir(out, 'COH1') / 'cohort.vcf.bgz').read_text().split() == [
        'merge',
        '-0',
        *(f'vcfs/{i}/{sg_id}.segments.vcf.gz' for i, sg_id in enumerate(SGS['COH1'], start=1)),
    ]
    # every cohort's VCF, new and reused, in cohort order
    assert multicohort_vcf(out).read_text().split() == ['merge', *(f'vcfs/{i}/cohort.vcf.bgz' for i in [1, 2, 3])]


def test_each_dataset_is_split_from_the_multicohort_vcf(run):
    result, out, _tasks = run()
    assert result.returncode == 0, console(result)
    for ds, sg_ids in DATASET_SGS.items():
        assert dataset_vcf(out, ds).read_text().split() == [
            'bcftools',
            'view',
            f'{HASH}.vcf.bgz',
            '--force-samples',
            '-S',
            ','.join(sg_ids),
            '-c',
            '1',
        ]


def test_registration_uses_the_published_paths_and_each_outputs_project(run, tmp_path):
    config = tmp_path / 'qc.config'
    config.write_text(
        "process { withName: 'RECALCULATE_QUALITY' { ext.stub_qc_status = [CPG3: 'EXCESSIVE_NUMBER_OF_EVENTS'] } }\n"
    )
    result, out, tasks = run('-c', str(config), '--register', 'true')
    assert result.returncode == 0, console(result)
    assert tags(tasks, 'REGISTER_COHORT_VCF') == {'COH1', 'COH2'}

    for cohort_id, capture, failures in [
        ('COH1', 'capture_a', '{"CPG3":"EXCESSIVE_NUMBER_OF_EVENTS"}'),
        ('COH2', 'capture_b', '{}'),
    ]:
        vcf = cohort_dir(out, cohort_id) / 'cohort.vcf.bgz'
        assert command(tasks, tmp_path, f'REGISTER_COHORT_VCF ({cohort_id})') == (
            f'--project {COHORT_DATASET[cohort_id]} --output {vcf} --type gcnv_cohort_vcf --secondary index={vcf}.tbi '
            f'--cohorts {cohort_id} --meta capture={tmp_path}/data/{capture}.interval_list qc_failures={failures} '
            'sequencing_type=exome ar-guid=local-test'
        )

    vcf = multicohort_vcf(out)
    assert command(tasks, tmp_path, f'REGISTER_MULTICOHORT ({HASH})') == (
        f'--project {PROJECT} --output {vcf} --type cnv --secondary index={vcf}.tbi --cohorts COH1 COH2 COH3 '
        f'--meta cohort_hash={HASH} cohorts=COH1,COH2,COH3 sequencing_type=exome ar-guid=local-test'
    )
    for ds, sg_ids in DATASET_SGS.items():
        vcf = dataset_vcf(out, ds)
        assert command(tasks, tmp_path, f'REGISTER_DATASET_VCF ({ds})') == (
            f'--project {ds} --output {vcf} --type single_dataset_cnv --secondary index={vcf}.tbi '
            f'--sgs {" ".join(sg_ids)} --meta cohort_hash={HASH} sequencing_type=exome ar-guid=local-test'
        )


@pytest.mark.parametrize(
    'selectors',
    [
        # a failed read count drops its SG's cohort
        {'COLLECT_READ_COUNTS': "meta.id == 'CPG5'"},
        # a failed shard
        {'GERMLINE_CNV': "meta.id == 'COH2' && shard.name == 'part1'"},
        # a failed per-SG step after segmentation
        {'RECALCULATE_QUALITY': "meta.id == 'CPG4'"},
        # a failed registration: the cohort VCF exists, but isn't registered, so the next run trains it again
        {'REGISTER_COHORT_VCF': "meta.id == 'COH2'"},
    ],
)
def test_a_failed_cohort_is_dropped_and_holds_back_the_cross_cohort_outputs(run, tmp_path, selectors):
    result, out, tasks = run('-c', inject(tmp_path, 'fail.config', selectors), '--register', 'true')
    # ignored failures don't fail the run, and the failed task was retried once
    assert result.returncode == 0, console(result)
    (process,) = selectors
    assert sum(short(t) == process and t['status'] == 'FAILED' for t in tasks) == 2
    # the other cohort carries on, and is registered for the next run to reuse
    assert (cohort_dir(out, 'COH1') / 'cohort.vcf.bgz').exists()
    assert 'COH1' in tags(tasks, 'REGISTER_COHORT_VCF')
    # but no cross-cohort output is made without COH2
    for name in ['MERGE_MULTICOHORT', 'SPLIT_BY_DATASET', 'REGISTER_MULTICOHORT', 'REGISTER_DATASET_VCF']:
        assert not [t for t in tasks if name in t['name']], name
    assert not multicohort_vcf(out).exists()
    assert not dataset_vcf(out, PROJECT).exists()


def test_a_failed_dataset_split_drops_only_that_dataset(run, tmp_path):
    fail = inject(tmp_path, 'fail.config', {'SPLIT_BY_DATASET': "meta.id == 'ds'"})
    result, out, tasks = run('-c', fail, '--register', 'true')
    assert result.returncode == 0, console(result)
    assert tags(tasks, 'REGISTER_MULTICOHORT') == {HASH}
    assert tags(tasks, 'REGISTER_DATASET_VCF') == {OTHER}
    assert not dataset_vcf(out, PROJECT).exists()


def test_registered_cross_cohort_outputs_are_not_made_again(run, tmp_path, metamist):
    registered = touch(tmp_path / 'elsewhere' / 'mc.vcf.bgz', 'registered multi-cohort VCF\n')
    touch(tmp_path / 'elsewhere' / 'mc.vcf.bgz.tbi')
    edit(tmp_path, 'multicohort.tsv', MULTICOHORT_COLUMNS, **{HASH: {'registered': 'true', 'vcf': registered}})
    edit(tmp_path, 'datasets.tsv', DATASET_COLUMNS, other={'registered': 'true'})
    result, out, tasks = run('--register', 'true')
    assert result.returncode == 0, console(result)
    assert not [t for t in tasks if 'MERGE_MULTICOHORT' in t['name']]
    assert not tags(tasks, 'REGISTER_MULTICOHORT')
    # the dataset still to make is split from the registered multi-cohort VCF
    assert tags(tasks, 'SPLIT_BY_DATASET') == {PROJECT}
    assert dataset_vcf(out, PROJECT).read_text().split()[2] == 'mc.vcf.bgz'
    assert not dataset_vcf(out, OTHER).exists()
    text = console(result)
    assert f'the multi-cohort VCF of cohort hash {HASH} is already registered: {registered}' in text
    assert f'{OTHER}: its CNV VCF for cohort hash {HASH} is already registered' in text
    # the cohorts are still trained and registered
    assert tags(tasks, 'REGISTER_COHORT_VCF') == {'COH1', 'COH2'}
    assert metamist  # the fixture's files are where the sheet says


def test_a_run_of_done_cohorts_only_makes_the_cross_cohort_outputs(run, tmp_path):
    vcf = cohort_dir(tmp_path / 'results', 'COH3') / 'cohort.vcf.bgz'
    for cohort_id in ['COH1', 'COH2']:
        touch(cohort_dir(tmp_path / 'results', cohort_id) / 'cohort.vcf.bgz', f'{cohort_id} cohort VCF\n')
        touch(cohort_dir(tmp_path / 'results', cohort_id) / 'cohort.vcf.bgz.tbi')
    edit(
        tmp_path,
        'cohorts.tsv',
        COHORT_COLUMNS,
        COH1={'kind': 'done', 'cohort_vcf': str(vcf).replace('COH3', 'COH1')},
        COH2={'kind': 'done', 'cohort_vcf': str(cohort_dir(tmp_path / 'results', 'COH2') / 'cohort.vcf.bgz')},
    )
    (tmp_path / 'sheet' / 'samplesheet.tsv').write_text('\t'.join(COLUMNS) + '\n')
    result, out, tasks = run('--register', 'true')
    assert result.returncode == 0, console(result)
    assert {short(t) for t in tasks} == {
        'BUILD_SAMPLESHEET',
        'PREFLIGHT',
        'MERGE_VCFS',
        'UPDATE_VCF_ATTRIBUTES',
        'INDEX_VCF',
        'REGISTER_MULTICOHORT',
        'SPLIT_BY_DATASET',
        'REGISTER_DATASET_VCF',
    }
    assert multicohort_vcf(out).exists()


def test_existing_outputs_fail_the_run_before_any_work(run):
    _result, out, _tasks = run()
    (cohort_dir(out, 'COH2') / 'sg' / 'CPG4.ratios.tsv').unlink()  # one SG partly present still clashes on the rest
    touch(cohort_dir(out, 'COH2') / 'sg' / 'CPG9.ratios.tsv')  # unrelated, ignored

    # a new arGuid, so the run-records check passes
    result, _out, tasks = run(ar_guid='second')
    assert result.returncode != 0
    text = console(result)
    # 2 cohorts x 4 files, and 5 SGs x 6 files, less the deleted one. Existing read counts don't clash
    assert '37 output(s) of cohorts to train already exist' in text
    assert f'{cohort_dir(out, "COH1")}/cohort.vcf.bgz' in text
    assert f'{cohort_dir(out, "COH2")}/sg/CPG4.qc_status.txt' in text
    assert 'counts.tsv.gz' not in text
    assert 'CPG9' not in text
    assert not completed(tasks)


def test_resume_finishes_a_failed_cohort_and_then_the_cross_cohort_outputs(run, tmp_path):
    fail = inject(tmp_path, 'fail.config', {'JOINT_SEGMENTATION': "meta.id == 'COH2'"})
    result, out, tasks = run('-c', fail, '--register', 'true')
    assert result.returncode == 0, console(result)
    assert not multicohort_vcf(out).exists()

    # the sample sheet and the pre-flight check are cached, so COH1's published files aren't a clash, and only the
    # failed task, and what waited on it, run
    result, out, tasks = run('-resume', '--register', 'true')
    assert result.returncode == 0, console(result)
    assert {'BUILD_SAMPLESHEET (standard)', 'PREFLIGHT'} <= {t['name'] for t in tasks if t['status'] == 'CACHED'}
    ran = {process_of(t) for t in tasks if t['status'] == 'COMPLETED'}
    assert 'GCNV:DETERMINE_PLOIDY' not in ran
    assert 'GCNV:JOINT_SEGMENTATION' in ran
    assert tags(tasks, 'REGISTER_COHORT_VCF') == {'COH1', 'COH2'}
    assert multicohort_vcf(out).exists()
    assert dataset_vcf(out, OTHER).exists()


def test_reusing_an_ar_guid_fails_before_any_task(run):
    result, out, _tasks = run()
    assert result.returncode == 0, console(result)
    result, _out, tasks = run()
    assert result.returncode != 0
    assert 'Run records for arGuid local-test already exist' in console(result)
    assert f'{run_dir(out)}/samplesheet.tsv' in console(result)
    assert not tasks


def test_test_access_level_registers_in_test_projects(run, tmp_path):
    result, _out, tasks = run('--accessLevel', 'test', '--register', 'true')
    assert result.returncode == 0, console(result)
    assert command(tasks, tmp_path, 'REGISTER_COHORT_VCF (COH2)').startswith(f'--project {OTHER}-test ')
    assert command(tasks, tmp_path, f'REGISTER_MULTICOHORT ({HASH})').startswith(f'--project {PROJECT}-test ')
    assert command(tasks, tmp_path, f'REGISTER_DATASET_VCF ({OTHER})').startswith(f'--project {OTHER}-test ')


def test_tasks_are_labelled_with_the_dataset_they_bill(run, tmp_path):
    config = tmp_path / 'labels.config'
    config.write_text(
        'process { beforeScript = { "echo LABEL=${task.resourceLabels.dataset}" } }\n',
    )
    result, _out, tasks = run('-c', str(config), '--register', 'true')
    assert result.returncode == 0, console(result)
    expected = {
        'COLLECT_READ_COUNTS': lambda tag: SG_DATASET[tag],
        'POSTPROCESS_CALLS': lambda tag: COHORT_DATASET['COH1' if tag in SGS['COH1'] else 'COH2'],
        'RECALCULATE_QUALITY': lambda tag: COHORT_DATASET['COH1' if tag in SGS['COH1'] else 'COH2'],
        'DETERMINE_PLOIDY': lambda tag: COHORT_DATASET[tag],
        'GERMLINE_CNV': lambda tag: COHORT_DATASET[tag.split()[0]],
        'REGISTER_COHORT_VCF': lambda tag: COHORT_DATASET[tag],
        'SPLIT_BY_DATASET': lambda tag: tag,
        'REGISTER_MULTICOHORT': lambda _tag: PROJECT,
        'PREPARE_INTERVALS': lambda _tag: PROJECT,
        'BUILD_SAMPLESHEET': lambda _tag: PROJECT,
    }
    checked = 0
    for t in tasks:
        if short(t) in expected and t['name'] != 'PREFLIGHT':
            tag = t['name'].split('(', 1)[1].rstrip(')')
            log = (task_dir(tasks, tmp_path, t['name']) / '.command.log').read_text()
            assert f'LABEL={expected[short(t)](tag)}' in log, t['name']
            checked += 1
    assert checked == 4 + 5 + 5 + 2 + 2 * SHARDS + 2 + 2 + 1 + 2 + 1


@pytest.mark.parametrize(
    ('args', 'message'),
    [
        (('--accessLevel', 'prod'), "--accessLevel must be full, standard or test, got 'prod'"),
        (('--cohorts', ' , '), '--cohorts must name at least one cohort'),
        (('--cohorts', 'COH1,COH9'), '--cohort_captures has no capture for COH9'),
        (('--cohort_captures', 'COH1=a'), '--cohort_captures must be a map of cohort ID to capture interval list'),
        (('--interval_shards', 'chr1'), '--interval_shards must be a list of lists of contigs'),
        (('--num_samples_per_scatter_block', '0'), '--num_samples_per_scatter_block must be at least 1, got 0'),
        (('--ref_fasta', '/refs/ref.fa.bgz'), '--ref_fasta must end .fasta, .fa or .fna'),
        (('--register', 'maybe'), 'Parameter `register` with type Boolean cannot be assigned to maybe'),
    ],
)
def test_invalid_params_fail_early(run, args, message):
    result, _out, tasks = run(*args)
    assert result.returncode != 0
    assert message in console(result)
    assert not tasks


@pytest.mark.parametrize(
    ('sheet', 'changes', 'message'),
    [
        ('samplesheet.tsv', {'COH1': {'cram_ref': ''}}, 'CPG1: a row needs cram, and cram_ref'),
        ('cohorts.tsv', {'COH3': {'cohort_vcf': ''}}, "COH3: a done cohort's row needs cohort_vcf"),
        ('cohorts.tsv', {'COH2': {'kind': 'skip'}}, "Unknown kind 'skip' for COH2, expected train"),
        ('cohorts.tsv', {'COH1': {'sg_count': '4'}}, 'COH1: the sample sheet has 3 SGs for it'),
        ('datasets.tsv', {'other': {'dataset': 'third'}}, 'datasets.tsv must have a row for each'),
    ],
)
def test_a_bad_sheet_fails_before_any_work(run, tmp_path, sheet, changes, message):
    columns = {'samplesheet.tsv': COLUMNS, 'cohorts.tsv': COHORT_COLUMNS, 'datasets.tsv': DATASET_COLUMNS}[sheet]
    if sheet == 'samplesheet.tsv':
        # by the first SG of the cohort
        path = tmp_path / 'sheet' / sheet
        rows = read_tsv(path)
        first = next(row for row in rows if row['cohort_id'] in changes)
        first.update(next(iter(changes.values())))
        write_tsv(rows, columns, path)
    else:
        edit(tmp_path, sheet, columns, **changes)
    result, _out, tasks = run()
    assert result.returncode != 0
    assert message in console(result)
    assert not completed(tasks)
