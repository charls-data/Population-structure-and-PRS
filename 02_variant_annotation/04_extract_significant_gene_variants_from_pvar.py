#!/usr/bin/env python3
# Extract significant gene variants from PVAR

"""CHARLS: extract the variants within all *strictly significant* REGENIE genes.

Input files are those used by the FINAL, batch-clean Figure 5a/5b analysis.
This script DOES NOT infer REF/ALT from variant IDs. It joins each original
REGENIE variant ID to the exact REF/ALT from the PLINK2 PVAR source.
The local ID can be CHR_POS_ALT_REF or any other allele ordering.
It prepares exact GRCh38 CHR/POS/REF/ALT keys for database comparison.

Dependencies: Python >= 3.9; optional plink2 for calculating cohort ALT frequencies.
"""
from __future__ import annotations

import argparse
import csv
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

# EDIT IF NEEDED
WORK = Path('./rare_analysis')
BT05 = WORK / 'regenie_step2_BT_stats_v2_strict_clean/05_gene_best_corrected.tsv'
QT05 = WORK / 'regenie_step2_QT_stats_v2_strict_clean/05_gene_best_corrected.tsv'
GENE_DIR = WORK / 'batch_variant_QC_strict/batch_clean'
SETLIST = GENE_DIR / 'regenie.setlist.txt'
ANNOT = GENE_DIR / 'regenie.annotation.txt'
MASK_DEF = GENE_DIR / 'regenie.masks.txt'
PFILE = GENE_DIR / 'rare_burden_strict_batchclean'     # PLINK2 PGEN prefix
PVAR = Path(str(PFILE) + '.pvar')                 # REF/ALT ground truth; REQUIRED
OUTPUT = WORK / 'significant_gene_variant_inventory_corrected'
EXCLUDE_QT_PHENOTYPES = {'bl_hgb', 'rare_QT2_bl_hgb'}   # same rule as final Fig. 5b

COLS_SIG = ['MODE', 'PHENO', 'GENE', 'TEST', 'MASK', 'AAF_BIN',
            'RAW_LOG10P', 'GENE_BONF_LOG10P', 'GENE_BONF_P_SCI',
            'N_TEST_ROWS_GENE', 'REGENIE_ID', 'ALLELE1']
COLS_SITE = ['GENE', 'VARIANT_ID', 'VARIANT_KEY', 'CHR', 'POS', 'REF', 'ALT',
             'ANNOTATION_CATEGORY', 'N_SIGNIFICANT_TRAITS', 'SIGNIFICANT_TRAITS',
             'N_MASK_COMPATIBLE_ASSOC', 'MASK_COMPATIBLE_ASSOC',
             'ALT_AF', 'ALT_AC_EST', 'OBS_CT', 'BUILD']
COLS_PAIRS = ['MODE', 'PHENO', 'GENE', 'BEST_TEST', 'BEST_MASK', 'AAF_BIN',
              'GENE_BONF_P_SCI', 'VARIANT_ID', 'VARIANT_KEY',
              'CHR', 'POS', 'REF', 'ALT', 'ANNOTATION_CATEGORY',
              'MASK_CATEGORY_MATCH', 'AAF_MATCH', 'POSSIBLE_IN_BEST_MASK',
              'ALT_AF', 'ALT_AC_EST', 'OBS_CT']

def must_exist(paths):
    missing = [str(p) for p in paths if not p.is_file()]
    if missing:
        raise FileNotFoundError('Missing required file(s):\n  ' + '\n  '.join(missing) +
                                '\nThese must be the FINAL strict batch-clean inputs.')

def truth(v):
    v = str(v).strip().lower()
    if v in {'true', '1', 'yes', 't'}:
        return True
    if v in {'false', '0', 'no', 'f'}:
        return False
    raise ValueError(f'Unrecognized strict-significance flag: {v!r}')

def read_hits(path, mode, include_qt_hgb):
    hits = []
    with path.open(newline='', encoding='utf-8-sig') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        required = {'GENE', 'PHENO', 'PASS_HIERARCHICAL_BONF',
                    'GENE_BONF_LOG10P', 'TEST', 'MASK', 'AAF_BIN'}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'{path}: missing {sorted(required-set(reader.fieldnames or []))}')
        seen = set()
        for row in reader:
            if not truth(row['PASS_HIERARCHICAL_BONF']):
                continue
            gene, pheno = row['GENE'].strip(), row['PHENO'].strip()
            if mode == 'QT' and not include_qt_hgb and pheno in EXCLUDE_QT_PHENOTYPES:
                continue
            if (mode, pheno, gene) in seen:
                raise ValueError(f'Duplicate significant association: {mode}/{pheno}/{gene}')
            seen.add((mode, pheno, gene))
            x = {'MODE': mode, 'PHENO': pheno, 'GENE': gene,
                 'TEST': row.get('TEST', ''), 'MASK': row.get('MASK', ''),
                 'AAF_BIN': row.get('AAF_BIN', ''),
                 'RAW_LOG10P': row.get('LOG10P', ''),
                 'GENE_BONF_LOG10P': row.get('GENE_BONF_LOG10P', ''),
                 'GENE_BONF_P_SCI': row.get('GENE_BONF_P_SCI', ''),
                 'N_TEST_ROWS_GENE': row.get('N_TEST_ROWS_GENE', ''),
                 'REGENIE_ID': row.get('ID', ''), 'ALLELE1': row.get('ALLELE1', '')}
            hits.append(x)
    return hits

def read_sets(path, genes):
    """REGENIE setlist: GENE CHR POS variant_id1,variant_id2,..."""
    sets = {}
    with path.open(encoding='utf-8-sig') as f:
        for n, line in enumerate(f, 1):
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.strip().split(None, 3)
            if len(fields) < 4 or fields[0] not in genes:
                continue
            gene = fields[0]
            if gene in sets:
                raise ValueError(f'Duplicate gene in setlist: {gene}')
            sites = [x.strip() for x in fields[3].split(',') if x.strip()]
            if len(sites) != len(set(sites)):
                raise ValueError(f'{gene}: duplicate variant IDs in setlist')
            sets[gene] = sites
    missing = genes - set(sets)
    if missing:
        raise RuntimeError(f'Significant genes missing from setlist: {sorted(missing)}')
    return sets

def read_annotations(path, gene_sets):
    wanted = {(v, gene) for gene, vids in gene_sets.items() for v in vids}
    ann = defaultdict(set)
    with path.open(encoding='utf-8-sig') as fh:
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            x = line.split()
            if len(x) >= 3 and (x[0], x[1]) in wanted:
                ann[(x[0], x[1])].add(x[2])
    missing = wanted - set(ann)
    if missing:
        ex = sorted(missing)[:8]
        raise RuntimeError(f'Annotation missing for {len(missing)} gene-variant entries; e.g. {ex}. '
                           'Verify ANNOT and SETLIST are from the same batch-clean run.')
    return ann

def read_masks(path):
    masks = {}
    with path.open(encoding='utf-8-sig') as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            p = line.split(None, 1)
            if len(p) < 2:
                raise ValueError(f'Malformed mask definition: {line}')
            name = p[0]
            if name in masks:
                raise ValueError(f'Duplicate mask: {name}')
            masks[name] = {s.strip().lower() for s in re.split(r'[,;\s]+', p[1]) if s.strip()}
    if not masks:
        raise RuntimeError('Empty mask definition file')
    return masks

def read_pvar_sites(path, wanted):
    """Resolve CHROM/POS/REF/ALT by exact *ID* from PVAR; never parse ID alleles.

    Memory scales with the selected variants, not the whole PVAR. Rejects duplicate
    IDs and multiallelic rows to avoid silently choosing an incorrect allele.
    """
    import gzip
    op = gzip.open if str(path).endswith('.gz') else open
    sites = {}
    header = None
    with op(path, 'rt', encoding='utf-8-sig') as f:
        for lineno, line in enumerate(f, 1):
            if line.startswith('##') or not line.strip():
                continue
            if line.startswith('#CHROM'):
                header = line.lstrip('#').rstrip('\n').split('\t')
                required = {'CHROM', 'POS', 'ID', 'REF', 'ALT'}
                if not required.issubset(header):
                    raise ValueError(f'{path}: PVAR missing columns {sorted(required - set(header))}')
                ix = {x: header.index(x) for x in required}
                continue
            if header is None:
                raise ValueError(f'{path}:{lineno}: expected #CHROM header')
            vals = line.rstrip('\n').split('\t')
            vid = vals[ix['ID']]
            if vid not in wanted:
                continue
            if vid in sites:
                raise ValueError(f'{path}: duplicate variant ID {vid!r}')
            chrom = vals[ix['CHROM']].removeprefix('chr').upper()
            chrom = str(int(chrom)) if chrom.isdigit() else chrom
            pos = int(vals[ix['POS']])
            ref = vals[ix['REF']].upper()
            alt = vals[ix['ALT']].upper()
            if (pos < 1 or not re.fullmatch(r'[ACGTN]+', ref)
                    or not re.fullmatch(r'[ACGTN]+', alt)
                    or ref == alt):
                raise ValueError(f'Invalid PVAR reference/alternative for {vid!r}: {ref}/{alt}')
            if ',' in alt:
                raise ValueError(f'Multiallelic PVAR variant must be split: {vid}')
            # The ID supplies only the identity key. As a sanity check, if its
            # first two fields look like chr_pos, they must match the PVAR locus.
            m = re.match(r'^(?:chr)?([0-9]{1,2}|X|Y|M|MT)_(\d+)_', vid, flags=re.I)
            if m:
                idchr = str(int(m.group(1))) if m.group(1).isdigit() else m.group(1).upper()
                if (idchr, int(m.group(2))) != (chrom, pos):
                    raise ValueError(f'ID/PVAR locus conflict: ID={vid} PVAR={chrom}:{pos}')
            sites[vid] = (chrom, pos, ref, alt)
    absent = wanted - sites.keys()
    if absent:
        raise RuntimeError(f'{len(absent)} setlist IDs missing from PVAR; first: {sorted(absent)[:8]}')
    return sites

def verify_ref_against_fasta(positions, path):
    """Check entire PVAR REF, including multibase indel anchors, against FASTA.

    Requires a standard uncompressed FASTA with a samtools-style .fai index.
    """
    fai_path = Path(str(path) + '.fai')
    must_exist([path, fai_path])
    idx = {}
    with fai_path.open() as f:
        for line in f:
            a = line.rstrip('\n').split('\t')
            if len(a) >= 5:
                idx[a[0]] = tuple(map(int, a[1:5]))  # length, offset, linebases, linewidth
    mismatches = []
    with path.open('rb') as f:
        for vid, (chrom, pos, ref, alt) in positions.items():
            ck = chrom if chrom in idx else 'chr'+chrom
            if ck not in idx:
                raise ValueError(f'{chrom}: absent from FASTA index; variant {vid}')
            length, offset, bases, width = idx[ck]
            if pos + len(ref) - 1 > length:
                raise ValueError(f'PVAR REF beyond chromosome end: {vid}')
            seq = []
            for i in range(len(ref)):
                p0 = pos - 1 + i
                f.seek(offset + (p0 // bases) * width + (p0 % bases))
                seq.append(f.read(1).decode('ascii').upper())
            reference = ''.join(seq)
            if reference != ref:
                mismatches.append((vid, ref, reference))
    if mismatches:
        examples = '\n  '.join(f'{v}: PVAR_REF={r}, FASTA_REF={f}' for v,r,f in mismatches[:10])
        raise RuntimeError(f'{len(mismatches)} PVAR REF alleles differ from FASTA!\n  {examples}\nDo not export or submit API queries.')
    print(f'[INFO] Verified complete REF alleles of {len(positions)} variants against {path}')

def read_afreq(path):
    """PLINK2 .afreq, ID REF ALT ALT_FREQS OBS_CT. Values are ALT (not MAF)."""
    freq = {}
    # PLINK2 uses whitespace-separated .afreq columns.
    with path.open(encoding='utf-8-sig') as fh:
        first = next((s.strip() for s in fh if s.strip() and not s.startswith('##')), None)
        if first is None:
            raise ValueError(f'Empty AFREQ: {path}')
        columns = first.lstrip('#').split()
        for need in ['ID', 'ALT_FREQS']:
            if need not in columns:
                raise ValueError(f'{path}: expected {need} in header {columns}')
        for line in fh:
            if not line.strip() or line.startswith('#'):
                continue
            vals = line.strip().split()
            if len(vals) != len(columns):
                raise ValueError(f'Malformed AFREQ row: {line[:130]}')
            row = dict(zip(columns, vals))
            af = row['ALT_FREQS']
            if ',' in af:
                continue  # multiallelic AFREQ rows cannot be joined unambiguously
            try:
                af = float(af)
            except ValueError:
                continue
            if not 0 <= af <= 1:
                raise ValueError(f'Invalid ALT frequency for {row["ID"]}: {af}')
            obs = row.get('OBS_CT', '')
            try:
                obs_n = int(obs)
            except (ValueError, TypeError):
                obs_n = None
            if row['ID'] in freq:
                raise ValueError(f'Duplicate ID in AFREQ {row["ID"]}')
            freq[row['ID']] = {'AF': af, 'OBS_CT': obs_n, 'REF': row.get('REF', ''),
                               'ALT': row.get('ALT', '')}
    return freq

def af_bin_status(vid, aaf, freq_info):
    """Return PASS / FAIL / UNKNOWN; no claim of exact REGENIE mask membership."""
    aaf = str(aaf).strip().lower()
    if aaf in {'all', '1', '1.0'}:
        return 'PASS'
    d = freq_info.get(vid)
    if d is None:
        return 'UNKNOWN_NO_AF'
    af = d['AF']
    if aaf == 'singleton':
        if d['OBS_CT'] is None:
            return 'UNKNOWN_NO_AC'
        ac = af * d['OBS_CT']
        return 'PASS' if abs(ac - 1) <= 0.02 else 'FAIL'
    try:
        cutoff = float(aaf)
    except ValueError:
        return 'UNKNOWN_AAF_BIN'
    return 'PASS' if 0 < af <= cutoff + 1e-12 else 'FAIL'

def write_tsv(path, header, rows):
    with path.open('w', encoding='utf-8', newline='') as fw:
        wr = csv.DictWriter(fw, fieldnames=header, delimiter='\t', extrasaction='ignore',
                            lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)

def compute_af(vids, out, args):
    if shutil.which(args.plink2) is None:
        raise RuntimeError('Cannot find plink2 in PATH. Use --afreq FILE or skip --compute-af.')
    pfile = Path(args.pfile)
    must_exist([Path(str(pfile) + ext) for ext in ('.pgen', '.pvar', '.psam')])
    idfile = out / '06_all_variant_ids.txt'
    af_prefix = out / 'selected_variant_af'
    cmd = [args.plink2, '--pfile', str(pfile), '--extract', str(idfile)]
    if args.keep:
        must_exist([Path(args.keep)])
        cmd += ['--keep', str(args.keep)]
    cmd += ['--freq', '--threads', str(args.threads), '--out', str(af_prefix)]
    print('[INFO] Computing frequencies using PLINK2:', ' '.join(cmd), flush=True)
    with (out / 'plink2_freq_command.log').open('w') as fh:
        subprocess.run(cmd, check=True, stdout=fh, stderr=subprocess.STDOUT)
    af = Path(str(af_prefix) + '.afreq')
    must_exist([af])
    if not args.keep:
        print('[WARN] No --keep specified. Frequencies apply to all samples in the PGEN, '
              'which may differ from the subset tested for some phenotypes.', file=sys.stderr)
    return af

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bt', type=Path, default=BT05)
    ap.add_argument('--qt', type=Path, default=QT05)
    ap.add_argument('--setlist', type=Path, default=SETLIST)
    ap.add_argument('--annotation', type=Path, default=ANNOT)
    ap.add_argument('--mask-def', type=Path, default=MASK_DEF)
    ap.add_argument('--out', type=Path, default=OUTPUT)
    ap.add_argument('--afreq', type=Path, help='Optional existing PLINK2 .afreq of same variants')
    ap.add_argument('--compute-af', action='store_true', help='Calculate ALT_AF from PGEN via plink2')
    ap.add_argument('--pfile', type=Path, default=PFILE)
    ap.add_argument('--pvar', type=Path, default=PVAR,
                    help='REQUIRED original PLINK2 .pvar with CHROM POS ID REF ALT. Never infer alleles from ID.')
    ap.add_argument('--fasta', type=Path, default=None,
                    help='Optional hg38 FASTA (+.fai) for complete PVAR REF verification, recommended')
    ap.add_argument('--keep', type=Path, help='Optional 2-column FID IID keep file for --compute-af')
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--plink2', default='plink2')
    ap.add_argument('--include-qt-hgb', action='store_true', help='Include QT hemoglobin pending QC')
    args = ap.parse_args()
    if args.afreq is not None and args.compute_af:
        ap.error('Use either --afreq or --compute-af, not both')
    must_exist([args.bt, args.qt, args.setlist, args.annotation, args.mask_def, args.pvar])
    args.out.mkdir(parents=True, exist_ok=True)

    hits = (read_hits(args.bt, 'BT', args.include_qt_hgb) +
            read_hits(args.qt, 'QT', args.include_qt_hgb))
    if not hits:
        raise RuntimeError('No strict significant associations found; verify input paths.')
    hits.sort(key=lambda x: (x['GENE'], x['MODE'], x['PHENO']))
    genes = {x['GENE'] for x in hits}
    print(f'[INFO] Strict significant genes: {len(genes)}; associations: {len(hits)}')
    if not args.include_qt_hgb and (len(genes), len(hits)) != (14, 23):
        print('[WARN] Expected 14 genes and 23 gene-trait associations from the final Fig. 5. '
              'Results differ. Check table versions and excluded phenotypes.', file=sys.stderr)
    write_tsv(args.out / '01_significant_gene_trait.tsv', COLS_SIG, hits)
    sets = read_sets(args.setlist, genes)
    anno = read_annotations(args.annotation, sets)
    masks = read_masks(args.mask_def)
    hits_by_gene = defaultdict(list)
    for x in hits:
        hits_by_gene[x['GENE']].append(x)
    all_ids = sorted({v for siteids in sets.values() for v in siteids})
    positions = read_pvar_sites(args.pvar, set(all_ids))
    print(f'[INFO] Retrieved reference-oriented alleles from {args.pvar}; never parsed REF/ALT from ID')
    if args.fasta:
        verify_ref_against_fasta(positions, args.fasta)
    (args.out / '00_allele_source.txt').write_text(
        f'Variant IDs = REGENIE setlist identifiers\nCHR POS REF ALT = PVAR {args.pvar}\n'
        f'FASTA validation = {args.fasta if args.fasta else "NOT_RUN"}\n'
        f'DO NOT parse alleles from identifier suffix\n', encoding='utf-8')
    (args.out / '06_all_variant_ids.txt').write_text('\n'.join(all_ids) + '\n', encoding='utf-8')
    af_path = compute_af(all_ids, args.out, args) if args.compute_af else args.afreq
    freq = {}
    if af_path:
        must_exist([af_path])
        freq = read_afreq(af_path)
        missing = set(all_ids) - set(freq)
        if missing:
            print(f'[WARN] {len(missing)} listed variants lack frequencies in {af_path}; '
                  'AAF eligibility for these remains unknown.', file=sys.stderr)
        for vid, f in freq.items():
            if vid not in positions:
                continue
            chrom, pos, ref, alt = positions[vid]
            if f['REF'] not in {'', ref} or f['ALT'] not in {'', alt}:
                raise RuntimeError(f'AFREQ REF/ALT mismatch at {vid}: '
                                   f'{f["REF"]}/{f["ALT"]} vs {ref}/{alt}')

    variant_rows, pair_rows, unique_groups = [], [], defaultdict(list)
    unknown_mask_names = set()
    for gene in sorted(genes):
        genehits = hits_by_gene[gene]
        gene_pheno_str = ';'.join(f"{x['MODE']}:{x['PHENO']}" for x in genehits)
        for vid in sets[gene]:
            chrom, pos, ref, alt = positions[vid]
            key = f'{chrom}_{pos}_{ref}_{alt}'
            cats = sorted(anno[(vid, gene)])
            lc = {c.lower() for c in cats}
            vfreq = freq.get(vid)
            af = vfreq['AF'] if vfreq else ''
            obs = vfreq['OBS_CT'] if vfreq and vfreq['OBS_CT'] is not None else ''
            ac = round(af * obs, 5) if vfreq and obs != '' else ''
            comp = []
            for h in genehits:
                maskname = h['MASK'].strip()
                names = masks.get(maskname)
                if names is None:
                    unknown_mask_names.add(maskname)
                    match = 'UNKNOWN_MASK'
                else:
                    match = 'YES' if lc.intersection(names) else 'NO'
                aafmatch = af_bin_status(vid, h['AAF_BIN'], freq)
                if match == 'NO' or aafmatch == 'FAIL':
                    candidate = 'NO'
                elif match == 'YES' and aafmatch == 'PASS':
                    candidate = 'YES_MASK_AND_AF'  # still may be excluded by REGENIE internals
                else:
                    candidate = 'POSSIBLE_NEEDS_CHECK'
                if match != 'NO':
                    comp.append(f"{h['MODE']}:{h['PHENO']}:{maskname}:{candidate}")
                    pair_rows.append({'MODE': h['MODE'], 'PHENO': h['PHENO'], 'GENE': gene,
                                      'BEST_TEST': h['TEST'], 'BEST_MASK': maskname,
                                      'AAF_BIN': h['AAF_BIN'],
                                      'GENE_BONF_P_SCI': h['GENE_BONF_P_SCI'],
                                      'VARIANT_ID': vid, 'VARIANT_KEY': key, 'CHR': chrom,
                                      'POS': pos, 'REF': ref, 'ALT': alt,
                                      'ANNOTATION_CATEGORY': ';'.join(cats),
                                      'MASK_CATEGORY_MATCH': match, 'AAF_MATCH': aafmatch,
                                      'POSSIBLE_IN_BEST_MASK': candidate,
                                      'ALT_AF': af, 'ALT_AC_EST': ac, 'OBS_CT': obs})
            row = {'GENE': gene, 'VARIANT_ID': vid, 'VARIANT_KEY': key,
                   'CHR': chrom, 'POS': pos, 'REF': ref, 'ALT': alt,
                   'ANNOTATION_CATEGORY': ';'.join(cats),
                   'N_SIGNIFICANT_TRAITS': len(genehits),
                   'SIGNIFICANT_TRAITS': gene_pheno_str,
                   'N_MASK_COMPATIBLE_ASSOC': len(comp),
                   'MASK_COMPATIBLE_ASSOC': ';'.join(comp),
                   'ALT_AF': af, 'ALT_AC_EST': ac, 'OBS_CT': obs, 'BUILD': 'GRCh38'}
            variant_rows.append(row)
            unique_groups[key].append(row)
    variant_rows.sort(key=lambda x: (int(x['CHR']) if x['CHR'].isdigit() else 100,
                                      int(x['POS']), x['REF'], x['ALT'], x['GENE']))
    pair_rows.sort(key=lambda x: (x['GENE'], x['MODE'], x['PHENO'], x['CHR'], int(x['POS'])))
    write_tsv(args.out / '02_all_variants_in_significant_genes.tsv', COLS_SITE, variant_rows)
    write_tsv(args.out / '03_best_mask_candidate_variants.tsv', COLS_PAIRS, pair_rows)

    unique_rows = []
    unknown_mask_keys = {r['VARIANT_KEY'] for r in pair_rows
                         if r['MASK_CATEGORY_MATCH'] == 'UNKNOWN_MASK'}
    for key, grp in unique_groups.items():
        v = grp[0]
        unique_rows.append({'VARIANT_KEY': key, 'CHR': v['CHR'], 'POS': v['POS'],
                            'REF': v['REF'], 'ALT': v['ALT'], 'BUILD': 'GRCh38',
                            'VARIANT_IDS': ';'.join(sorted({r['VARIANT_ID'] for r in grp})),
                            'GENES': ';'.join(sorted({r['GENE'] for r in grp})),
                            'CATEGORIES': ';'.join(sorted({c for r in grp for c in r['ANNOTATION_CATEGORY'].split(';')})),
                            'IN_ANY_BEST_MASK_CATEGORY': ('YES' if any(r['N_MASK_COMPATIBLE_ASSOC'] for r in grp)
                                                         else ('UNKNOWN' if key in unknown_mask_keys else 'NO')),
                            'SIGNIFICANT_TRAITS': ';'.join(sorted({p for r in grp for p in r['SIGNIFICANT_TRAITS'].split(';')})),
                            'ALT_AF': v['ALT_AF'], 'ALT_AC_EST': v['ALT_AC_EST']})
    unique_rows.sort(key=lambda x: (int(x['CHR']) if x['CHR'].isdigit() else 100, int(x['POS']), x['REF'], x['ALT']))
    write_tsv(args.out / '04_unique_variants_for_database_match.tsv',
              ['VARIANT_KEY', 'CHR', 'POS', 'REF', 'ALT', 'BUILD', 'VARIANT_IDS',
               'GENES', 'CATEGORIES', 'IN_ANY_BEST_MASK_CATEGORY',
               'SIGNIFICANT_TRAITS', 'ALT_AF', 'ALT_AC_EST'], unique_rows)

    counts = []
    for gene in sorted(genes):
        rr = [r for r in variant_rows if r['GENE'] == gene]
        pr = [r for r in pair_rows if r['GENE'] == gene]
        counts.append({'GENE': gene, 'N_SIGNIFICANT_TRAITS': len(hits_by_gene[gene]),
                       'N_SET_SITES': len(rr),
                       'N_BEST_MASK_CATEGORY_CANDIDATES': sum(bool(r['N_MASK_COMPATIBLE_ASSOC']) for r in rr),
                       'N_DISTINCT_POSSIBLE_BEST_MASK_SITES': len({r['VARIANT_ID'] for r in pr
                                                                     if r['POSSIBLE_IN_BEST_MASK'] != 'NO'}),
                       'N_CONFIRMED_MASK_AND_AF_SITES': len({r['VARIANT_ID'] for r in pr
                                                              if r['POSSIBLE_IN_BEST_MASK'] == 'YES_MASK_AND_AF'}),
                       'SIGNIFICANT_TRAITS': ';'.join(f"{h['MODE']}:{h['PHENO']}" for h in hits_by_gene[gene])})
    write_tsv(args.out / '05_significant_gene_counts.tsv',
              ['GENE', 'N_SIGNIFICANT_TRAITS', 'N_SET_SITES',
               'N_BEST_MASK_CATEGORY_CANDIDATES', 'N_DISTINCT_POSSIBLE_BEST_MASK_SITES',
               'N_CONFIRMED_MASK_AND_AF_SITES', 'SIGNIFICANT_TRAITS'], counts)

    candidate_ids = sorted({r['VARIANT_ID'] for r in pair_rows if r['POSSIBLE_IN_BEST_MASK'] != 'NO'})
    (args.out / '07_best_mask_candidate_ids.txt').write_text('\n'.join(candidate_ids) + ('\n' if candidate_ids else ''), encoding='utf-8')
    if unknown_mask_names:
        print('[WARN] Some best-test mask names were not present in --mask-def: '
              f'{sorted(unknown_mask_names)}. Their site membership remains UNKNOWN.', file=sys.stderr)
    print(f'[OK] {len(variant_rows)} gene-by-variant entries; {len(unique_rows)} unique genomic variants; '
          f'{len(candidate_ids)} variants potentially in at least one best mask.')
    print(f'[OK] Output: {args.out}')
    print('[NOTE] No novelty claims; compare 04 file using GRCh38 CHR,POS,REF,ALT.')
    if not freq:
        print('[NOTE] No ALT AF supplied: best-mask AAF threshold cannot be assessed. '
              'To add cohort frequencies, rerun with --compute-af.')

if __name__ == '__main__':
    main()
