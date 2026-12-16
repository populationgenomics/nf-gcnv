"""Metamist-shaped fixtures shared by the sample sheet and stub-run tests. Metamist is never contacted."""

from dataclasses import dataclass
from pathlib import Path

import pytest

PROJECT = 'ds'  # the analysis dataset
OTHER = 'other'  # a second dataset, so runs span two


def touch(path: Path, text: str = '') -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return str(path)


def sg(
    sg_id: str,
    analyses: list[dict] | None = None,
    project: str = PROJECT,
    participant: str | None = None,
    **fields: object,
) -> dict:
    """A sequencing group, shaped like the sample sheet query's cohort SGs. Its participant is P<n> for CPG<n>."""
    return {
        'id': sg_id,
        'type': 'exome',
        'technology': 'short-read',
        'sample': {
            'project': {'name': project},
            'participant': {'externalId': participant or sg_id.replace('CPG', 'P')},
        },
        'analyses': analyses or [],
    } | fields


def cohort(
    cohort_id: str,
    sgs: list[dict],
    project: str = PROJECT,
    analyses: list[dict] | None = None,
    status: str = 'active',
) -> dict:
    return {
        'id': cohort_id,
        'status': status,
        'project': {'name': project},
        'analyses': analyses or [],
        'sequencingGroups': sgs,
    }


def project(analyses: list[dict] | None = None, pedigree: list[dict] | None = None) -> dict:
    """A project as the per-project query returns it."""
    return {'analyses': analyses or [], 'pedigree': pedigree or []}


def ped(participant: str, family: int | None, **fields: object) -> dict:
    """
    A pedigree row as Metamist returns it, keyed by participant external IDs, with internal family IDs. fields may set
    paternal_id, maternal_id, sex and affected.
    """
    row = {'family_id': family, 'individual_id': participant, 'paternal_id': None, 'maternal_id': None}
    return row | {'sex': 0, 'affected': 0} | fields


def cram_analysis(analysis_id: int, output: str, **meta: str) -> dict:
    """A CRAM analysis as nf-align registers it."""
    secondary = {'index': {'path': f'{output}.crai'}}
    return {'id': analysis_id, 'type': 'cram', 'outputs': {'path': output, 'secondary_files': secondary}, 'meta': meta}


def cohort_vcf_analysis(
    analysis_id: int,
    vcf: str,
    capture: str,
    active: bool = True,
    status: str = 'COMPLETED',
) -> dict:
    """A gcnv_cohort_vcf analysis as this pipeline registers it, as the cohort query returns it (unfiltered)."""
    return {
        'id': analysis_id,
        'type': 'gcnv_cohort_vcf',
        'status': status,
        'active': active,
        'outputs': {'path': vcf, 'secondary_files': {'index': {'path': f'{vcf}.tbi'}}},
        'meta': {'capture': capture, 'qc_failures': '{}', 'sequencing_type': 'exome'},
    }


def hash_analysis(analysis_id: int, analysis_type: str, cohort_hash: str, path: str = 'gs://b/x.vcf.bgz') -> dict:
    """A cnv or single_dataset_cnv analysis, as this pipeline registers it."""
    meta = {'cohort_hash': cohort_hash, 'sequencing_type': 'exome'}
    return {'id': analysis_id, 'type': analysis_type, 'outputs': {'path': path}, 'meta': meta}


@dataclass
class Metamist:
    """What the sample sheet builder would fetch, and the captures it's given."""

    cohort_ids: list[str]
    cohorts: list[dict]
    projects: dict[str, dict]
    captures: dict[str, str]


@pytest.fixture
def metamist(tmp_path: Path) -> Metamist:
    """
    Three cohorts across two datasets, with local placeholder files so a stub run can stage them. Files the pipeline
    publishes sit where it publishes them, under <tmp_path>/results (the stub runs' output_root).

    COH1 (ds, capture A, to train): CPG1, CPG2, CPG3, all of ds. CPG1 is the child of CPG2 and of a father with no SG;
      CPG3 has no pedigree entry; CPG2's CRAM records its reference.
    COH2 (other, capture B, to train): CPG4 of other, with read counts already made, and CPG5 of ds.
    COH3 (ds, capture A, done): CPG6 of ds and CPG7 of other.
    """
    data = tmp_path / 'data'
    out = tmp_path / 'results'
    captures = {'A': touch(data / 'capture_a.interval_list'), 'B': touch(data / 'capture_b.interval_list')}
    crams = {}
    for sg_id in ['CPG1', 'CPG2', 'CPG3', 'CPG4', 'CPG5']:
        crams[sg_id] = touch(data / f'{sg_id}.cram')
        touch(data / f'{sg_id}.cram.crai')
    for name in ['masked.fasta', 'masked.fasta.fai', 'masked.dict', 'ref.fasta', 'ref.fasta.fai', 'ref.dict']:
        touch(data / name)
    touch(out / OTHER / 'exome' / 'gcnv' / 'CPG4.counts.tsv.gz')
    touch(out / OTHER / 'exome' / 'gcnv' / 'CPG4.counts.tsv.gz.tbi')
    done_vcf = touch(out / PROJECT / 'exome' / 'gcnv' / 'COH3' / 'cohort.vcf.bgz', 'COH3 cohort VCF\n')
    touch(out / PROJECT / 'exome' / 'gcnv' / 'COH3' / 'cohort.vcf.bgz.tbi')

    cohorts = [
        cohort(
            'COH1',
            [
                sg('CPG1', [cram_analysis(1, crams['CPG1'])]),
                sg('CPG2', [cram_analysis(2, crams['CPG2'], ref_fasta=str(data / 'ref.fasta'))]),
                sg('CPG3', [cram_analysis(3, crams['CPG3'])]),
            ],
        ),
        cohort(
            'COH2',
            [
                sg('CPG4', [cram_analysis(4, crams['CPG4'])], project=OTHER),
                sg('CPG5', [cram_analysis(5, crams['CPG5'])]),
            ],
            project=OTHER,
        ),
        cohort(
            'COH3',
            [sg('CPG6'), sg('CPG7', project=OTHER)],
            analyses=[cohort_vcf_analysis(10, done_vcf, captures['A'])],
        ),
    ]
    projects = {
        PROJECT: project(
            pedigree=[
                ped('P1', 11, paternal_id='P9', maternal_id='P2', sex=1, affected=2),
                ped('P2', 11, sex=2, affected=1),
                ped('P5', 15, sex=2),
                ped('P6', 16, sex=1),
            ],
        ),
        OTHER: project(pedigree=[ped('P4', 14, sex=1), ped('P7', 17, sex=2)]),
    }
    return Metamist(
        cohort_ids=['COH1', 'COH2', 'COH3'],
        cohorts=cohorts,
        projects=projects,
        captures={'COH1': captures['A'], 'COH2': captures['B'], 'COH3': captures['A']},
    )
