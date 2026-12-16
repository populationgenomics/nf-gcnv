#!/usr/bin/env python3

"""
Reads a cohort's DetermineGermlineContigPloidy calls, and uses each SG's X and Y ploidy to update the cohort's PED.
Writes the inferred-sex PED for gCNV, and the IDs of the aneuploid SGs: those whose X and Y ploidy isn't cleanly
XX or XY (inferred sex 0), plus any SGs of the cohort named with --aneuploid. Ported from cpg-flow-gcnv's
upgrade_ped_with_inferred_sex.py; the --aneuploid SGs are new, as cpg-flow-gcnv read them from config elsewhere.

    upgrade_ped_with_inferred_sex.py cohort.ped inferred_sex.ped aneuploid_sgs.txt ploidy-calls [--aneuploid CPG1]
"""

from argparse import ArgumentParser
from pathlib import Path

X_FEMALE: int = 2
Y_FEMALE: int = 0
X_MALE: int = 1
Y_MALE: int = 1


def find_sex(x_ploidy: int | None, y_ploidy: int | None) -> str:
    """
    The PED sex for these X and Y ploidies: 1 (male) for XY, 2 (female) for XX, else 0 (unknown or other).
    """
    if x_ploidy == X_MALE and y_ploidy == Y_MALE:
        return '1'
    if x_ploidy == X_FEMALE and y_ploidy == Y_FEMALE:
        return '2'
    return '0'


def wrangle_genotypes(ploidy_folder: str) -> tuple[dict[str, str], set[str]]:
    """
    Reads every SG's contig_ploidy.tsv in the ploidy calls folder (SAMPLE_<n>/contig_ploidy.tsv, whose first line is
    a read group header ending SM:<SG ID>).

    Returns:
        each SG's new sex, and the SGs that aren't cleanly XX or XY
    """
    new_sex_dict: dict[str, str] = {}
    aneuploid_samples: set[str] = set()
    for target_file in sorted(Path(ploidy_folder).glob('*/contig_ploidy.tsv')):
        with target_file.open() as handle:
            file_x: int | None = None
            file_y: int | None = None
            sgid = handle.readline().rstrip().split('SM:')[1]
            for line in handle:
                l_list = line.split()
                if l_list[0] == 'chrX':
                    file_x = int(l_list[1])
                if l_list[0] == 'chrY':
                    file_y = int(l_list[1])

        new_sex = find_sex(file_x, file_y)
        if new_sex == '0':
            aneuploid_samples.add(sgid)
        new_sex_dict[sgid] = new_sex

    return new_sex_dict, aneuploid_samples


def update_pedigree(original_ped: str, new_ped: str, new_sexes: dict[str, str]) -> None:
    """
    Rewrites the PED with each SG's inferred sex. As in cpg-flow-gcnv, it's written to the sixth column, which in a
    PED is the phenotype, so the sex column keeps the reported sex. Kept for a faithful port (docs/DESIGN.md, "Open
    questions").
    """
    with open(original_ped) as handle, open(new_ped, 'w') as out_handle:
        for line in handle:
            l_list = line.split()
            l_list[4] = new_sexes[l_list[1]]
            out_handle.write('\t'.join(l_list) + '\n')


def main(original_ped: str, new_ped: str, aneuploidies: str, ploidy_folder: str, named: list[str]) -> None:
    new_sexes, aneuploid = wrangle_genotypes(ploidy_folder)
    update_pedigree(original_ped, new_ped, new_sexes)
    # only the cohort's own SGs: --aneuploid is the run's whole list
    aneuploid |= set(named) & set(new_sexes)
    # written even if empty
    Path(aneuploidies).write_text(''.join(f'{sgid}\n' for sgid in sorted(aneuploid)))
    print(f'inferred sexes: {new_sexes}')
    print(f'aneuploid SGs: {sorted(aneuploid)}')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('original_ped')
    parser.add_argument('new_ped')
    parser.add_argument('aneuploidies')
    parser.add_argument('ploidy_folder')
    parser.add_argument('--aneuploid', nargs='*', default=[], help='SG IDs to list as aneuploid, if in the cohort')
    args = parser.parse_args()
    main(args.original_ped, args.new_ped, args.aneuploidies, args.ploidy_folder, args.aneuploid)
