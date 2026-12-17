#!/usr/bin/env python3
# Validate reference alleles GRCh38

"""Validate extracted CHARLS variant TSV against a local hg38 FASTA.

This step requires local copies of hg38.fa and hg38.fa.fai.
It never guesses REF/ALT from VARIANT_ID and NEVER swaps or complements alleles.
Inputs: 04_unique_variants_for_database_match.tsv from the PVAR-based extractor.
Outputs: <prefix>.audit.tsv, <prefix>.verified.tsv, <prefix>.needs_review.tsv.
No external Python packages or network access needed.
"""
import argparse
import collections
import csv
import gzip
from pathlib import Path
import sys

def open_text(path, mode):
    return gzip.open(path, mode, encoding='utf-8', newline='') if str(path).endswith('.gz') else open(path, mode, encoding='utf-8', newline='')

class FaidxReader:
    def __init__(self, fasta):
        self.fasta = Path(fasta)
        fai = Path(str(fasta) + '.fai')
        if not self.fasta.is_file() or not fai.is_file():
            raise FileNotFoundError(f'FASTA and its .fai required: {self.fasta}, {fai}')
        self.index = {}
        with fai.open(encoding='utf-8') as f:
            for line in f:
                a = line.rstrip('\n').split('\t')
                if len(a) >= 5:
                    self.index[a[0]] = tuple(int(x) for x in a[1:5])
        self.fh = self.fasta.open('rb')

    def close(self):
        self.fh.close()

    def fetch(self, chrom, pos, length):
        chrom = str(chrom).strip()
        options = [chrom]
        if chrom.lower().startswith('chr'):
            options.append(chrom[3:])
        else:
            options.append('chr' + chrom)
        if chrom == 'MT':
            options += ['chrM', 'M']
        if chrom in ('M', 'chrM'):
            options += ['MT', 'chrMT']
        name = next((x for x in options if x in self.index), None)
        if name is None:
            return None, 'CHROM_NOT_FOUND'
        seq_len, seq_off, line_bases, line_width = self.index[name]
        if pos < 1 or length < 1 or pos + length - 1 > seq_len:
            return None, 'OUT_OF_RANGE'
        bases = []
        for p0 in range(pos - 1, pos + length - 1):
            off = seq_off + (p0 // line_bases) * line_width + (p0 % line_bases)
            self.fh.seek(off)
            base = self.fh.read(1)
            if len(base) != 1:
                return None, 'FASTA_READ_ERROR'
            bases.append(base.decode('ascii').upper())
        return ''.join(bases), 'OK'

def validate(row, fa):
    chrom = str(row['CHR']).strip()
    ref = str(row['REF']).strip().upper()
    alt = str(row['ALT']).strip().upper()
    try:
        pos = int(row['POS'])
    except ValueError:
        return '', 'INVALID_POSITION'
    if not ref or not alt or ref == alt or ',' in alt or not set(ref + alt) <= set('ACGT'):
        return '', 'INVALID_OR_NON_ACGT_ALLELE'
    observed, status = fa.fetch(chrom, pos, len(ref))
    if status != 'OK':
        return '', status
    if observed == ref:
        return observed, 'REF_MATCH'
    # Diagnose likely orientation issue, but do NOT change any input allele.
    alt_observed, alt_status = fa.fetch(chrom, pos, len(alt))
    if alt_status == 'OK' and alt_observed == alt:
        return observed, 'ALT_MATCHES_REFERENCE_REVIEW'
    return observed, 'REF_MISMATCH_REVIEW'

def main():
    ap = argparse.ArgumentParser(description='Local phase-2 hg38 REF validation of extracted CHARLS variants')
    ap.add_argument('--input', required=True, type=Path, help='PVAR-based 04_unique_variants_for_database_match.tsv')
    ap.add_argument('--fasta', required=True, type=Path, help='Local uncompressed hg38.fa, with .fai index')
    ap.add_argument('--out-prefix', default='hg38_validation', type=Path)
    args = ap.parse_args()
    for p in (args.input, args.fasta):
        if not p.is_file():
            ap.error(f'Missing: {p}')
    audit_path = Path(str(args.out_prefix) + '.audit.tsv')
    good_path = Path(str(args.out_prefix) + '.verified.tsv')
    bad_path = Path(str(args.out_prefix) + '.needs_review.tsv')
    audit_path.parent.mkdir(parents=True, exist_ok=True)
    counts = collections.Counter()
    fa = FaidxReader(args.fasta)
    try:
        with open_text(args.input, 'rt') as fi, audit_path.open('w', encoding='utf-8', newline='') as fo, good_path.open('w', encoding='utf-8', newline='') as fg, bad_path.open('w', encoding='utf-8', newline='') as fb:
            reader = csv.DictReader(fi, delimiter='\t')
            if reader.fieldnames is None or not {'CHR', 'POS', 'REF', 'ALT'} <= set(reader.fieldnames):
                ap.error('Input TSV needs CHR, POS, REF, ALT columns')
            original_fields = list(reader.fieldnames)
            audit_fields = original_fields + ['HG38_REFERENCE_AT_POS', 'HG38_REF_CHECK']
            wa = csv.DictWriter(fo, fieldnames=audit_fields, delimiter='\t', extrasaction='ignore')
            wg = csv.DictWriter(fg, fieldnames=original_fields, delimiter='\t', extrasaction='ignore')
            wb = csv.DictWriter(fb, fieldnames=audit_fields, delimiter='\t', extrasaction='ignore')
            wa.writeheader(); wg.writeheader(); wb.writeheader()
            for row in reader:
                base, status = validate(row, fa)
                counts[status] += 1
                augmented = {**row, 'HG38_REFERENCE_AT_POS': base, 'HG38_REF_CHECK': status}
                wa.writerow(augmented)
                if status == 'REF_MATCH':
                    wg.writerow(row)
                else:
                    wb.writerow(augmented)
    finally:
        fa.close()
    print('hg38 validation:', dict(sorted(counts.items())))
    print('Audit:', audit_path)
    print('Verified (unchanged alleles):', good_path)
    print('Need review:', bad_path)
    if any(k != 'REF_MATCH' for k in counts):
        print('WARNING: Not all records have matching REF. Do not submit unverified records to Genos.', file=sys.stderr)
        return 1
    return 0

if __name__ == '__main__':
    sys.exit(main())
