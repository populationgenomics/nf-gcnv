"""bin/update_vcf_attributes.py: SVLEN, END and IDs on a merged gCNV VCF, reference-only rows dropped."""

import gzip

from update_vcf_attributes import update_line, update_vcf_attributes

FORMAT = 'GT:CN\t1:3'


def row(alt: str, info: str, pos: int = 1000, chrom: str = 'chr1') -> str:
    return f'{chrom}\t{pos}\t.\tN\t{alt}\t.\tPASS\t{info}\t{FORMAT}\n'


def test_svlen_comes_from_end():
    assert update_line(row('<DUP>', 'END=2000;SVTYPE=DUP')) == (
        f'chr1\t1000\tCNV_chr1_1000_2000_DUP\tN\t<DUP>\t.\tPASS\tEND=2000;SVTYPE=DUP;SVLEN=998\t{FORMAT}\n'
    )


def test_end_comes_from_svlen():
    assert update_line(row('<DEL>', 'SVLEN=998;SVTYPE=DEL', chrom='chrX')) == (
        f'chrX\t1000\tCNV_chrX_1000_2000_DEL\tN\t<DEL>\t.\tPASS\tSVLEN=998;SVTYPE=DEL;END=2000\t{FORMAT}\n'
    )


def test_both_are_kept_as_they_are():
    updated = update_line(row('<DEL>', 'END=1500;SVLEN=7'))
    assert updated.split('\t')[2] == 'CNV_chr1_1000_1500_DEL'
    assert updated.split('\t')[7] == 'END=1500;SVLEN=7'


def test_reference_only_rows_are_dropped():
    assert update_line(row('.', 'END=2000')) is None


def test_the_file_keeps_its_header(tmp_path):
    source = tmp_path / 'in.vcf.gz'
    with gzip.open(source, 'wt') as handle:
        handle.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCPG1\n')
        handle.write(row('.', 'END=1200') + row('<DUP>', 'END=2000', pos=1500))
    update_vcf_attributes(str(source), str(tmp_path / 'out.vcf.gz'))
    with gzip.open(tmp_path / 'out.vcf.gz', 'rt') as handle:
        lines = handle.read().splitlines()
    assert lines[:2] == ['##fileformat=VCFv4.2', '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCPG1']
    assert [line.split('\t')[2] for line in lines[2:]] == ['CNV_chr1_1500_2000_DUP']
