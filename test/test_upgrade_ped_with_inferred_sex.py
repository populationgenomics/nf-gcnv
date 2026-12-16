"""bin/upgrade_ped_with_inferred_sex.py: ploidy calls and a PED -> the inferred-sex PED and the aneuploid SGs."""

from pathlib import Path

import pytest
from upgrade_ped_with_inferred_sex import find_sex, main


def ploidy_call(folder: Path, index: int, sg_id: str, x: int, y: int) -> None:
    """One SG's contig_ploidy.tsv, as DetermineGermlineContigPloidy writes it."""
    sample = folder / f'SAMPLE_{index}'
    sample.mkdir(parents=True)
    rows = ['CONTIG\tPLOIDY\tGQ', 'chr1\t2\t100', f'chrX\t{x}\t90', f'chrY\t{y}\t80']
    (sample / 'contig_ploidy.tsv').write_text(f'@RG\tID:GATKCopyNumber\tSM:{sg_id}\n' + '\n'.join(rows) + '\n')


@pytest.mark.parametrize(
    ('x', 'y', 'sex'),
    [(1, 1, '1'), (2, 0, '2'), (1, 0, '0'), (2, 1, '0'), (3, 0, '0'), (None, None, '0')],
)
def test_only_clean_xx_and_xy_get_a_sex(x, y, sex):
    assert find_sex(x, y) == sex


def test_the_ped_and_aneuploid_sgs_are_written(tmp_path):
    calls = tmp_path / 'ploidy-calls'
    ploidy_call(calls, 0, 'CPG1', 1, 1)
    ploidy_call(calls, 1, 'CPG2', 2, 0)
    ploidy_call(calls, 2, 'CPG3', 1, 0)
    ped = tmp_path / 'cohort.ped'
    ped.write_text('11\tCPG1\t0\tCPG2\t2\t2\n11\tCPG2\t0\t0\t2\t1\nP3\tCPG3\t0\t0\t1\t0\n')

    main(str(ped), str(tmp_path / 'new.ped'), str(tmp_path / 'aneuploid.txt'), str(calls), ['CPG2', 'CPG9'])

    # the inferred sex replaces the reported sex (fifth column), and the phenotype is kept, unlike cpg-flow-gcnv
    assert (tmp_path / 'new.ped').read_text().splitlines() == [
        '11\tCPG1\t0\tCPG2\t1\t2',
        '11\tCPG2\t0\t0\t2\t1',
        'P3\tCPG3\t0\t0\t0\t0',
    ]
    # CPG3 detected, CPG2 named; CPG9 is named but isn't in the cohort
    assert (tmp_path / 'aneuploid.txt').read_text() == 'CPG2\nCPG3\n'


def test_no_aneuploid_sgs_still_writes_the_file(tmp_path):
    calls = tmp_path / 'ploidy-calls'
    ploidy_call(calls, 0, 'CPG1', 2, 0)
    ped = tmp_path / 'cohort.ped'
    ped.write_text('11\tCPG1\t0\t0\t2\t0\n')
    main(str(ped), str(tmp_path / 'new.ped'), str(tmp_path / 'aneuploid.txt'), str(calls), [])
    assert (tmp_path / 'aneuploid.txt').read_text() == ''
