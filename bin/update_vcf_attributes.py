#!/usr/bin/env python3

"""
Edits a merged, normalised gCNV VCF (bgzipped in, gzipped out), as cpg-flow-gcnv's update_vcf_attributes.py:
- rows without an alternate allele (reference-only) are dropped
- INFO.SVLEN is in the header but not on the rows: it's worked out from INFO.END, or END from SVLEN
- each row gets a unique ID, CNV_<chrom>_<start>_<end>_<alt>, alt without its brackets (DEL, DUP)

    update_vcf_attributes.py split.vcf.gz updated.vcf.gz
"""

import gzip
from argparse import ArgumentParser


def update_line(line: str) -> str | None:
    """One body row, updated, or None for a row without an alternate allele."""
    l_split = line.split('\t')

    # don't bother with null/WT/missing alleles
    if l_split[4] == '.':
        return None

    start = int(l_split[1])

    # e.g. "AN_Orig=61;END=56855888;SVTYPE=DUP"
    original_info: dict[str, str] = dict(el.split('=') for el in l_split[7].split(';'))

    # e.g. <DEL> -> DEL
    alt_allele = l_split[4][1:-1]
    chrom = l_split[0]

    if 'END' in original_info:
        end = original_info['END']
        if 'SVLEN' not in original_info:
            original_info['SVLEN'] = str(int(end) - start - 2)
    else:
        svlen = int(original_info['SVLEN'])
        original_info['END'] = str(start + svlen + 2)
        end = original_info['END']

    # unique after splitting multiallelics, as the alt allele is included
    l_split[2] = f'CNV_{chrom}_{start}_{end}_{alt_allele}'
    l_split[7] = ';'.join(f'{k}={v}' for k, v in original_info.items())
    return '\t'.join(l_split)


def update_vcf_attributes(input_tmp: str, output_file: str) -> None:
    """Reads the compressed VCF, and writes the edited one, compressed. Header lines are kept as they are."""
    with gzip.open(input_tmp, 'rt') as f, gzip.open(output_file, 'wt') as f_out:
        for line in f:
            if line.startswith('#'):
                f_out.write(line)
            elif (updated := update_line(line)) is not None:
                f_out.write(updated)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('input_tmp', help='Path to the input VCF file')
    parser.add_argument('output_file', help='Path to the output VCF file')
    args = parser.parse_args()
    update_vcf_attributes(args.input_tmp, args.output_file)
