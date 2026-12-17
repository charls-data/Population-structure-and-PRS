#!/usr/bin/env python3
# Export rare variant panel tables

"""CHARLS Figure 5 source-data export; Python >=3.8, standard library only.

Three inputs represent THREE different analyses:
  a: final REGENIE gene-best corrected BT/QT results and 03 annotation-gene reference
  b: EXACT TSV exported by the final Figure 5 burden forest plot (Fig5b_plot_data.tsv,
     panel b in the assembled figure)
  c: region carrier rates and permutation tests from rare_geo_carriers output

The exports contain aggregate data. Effect estimates come from the burden
model table and cannot be inferred from an omnibus P value.
"""
import argparse
import csv
import json
import math
import statistics
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

CHROM_LENGTHS=[248956422,242193529,198295559,190214555,181538259,170805979,
              159345973,145138636,138394717,133797422,135086622,133275309,
              114364328,107043718,101991189,90338345,83257441,80373285,
              58617616,64444167,46709983,50818468]
ORDER5=['North','East','Central','Southwest','Lingnan']
FIG5C_GENES=['HBB','LDLR','SLC22A12','TMPRSS11F']

def read_rows(filename):
    with open(filename,'r',encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')

def write_rows(path,cols,rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    with open(path,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=cols,delimiter='\t',extrasaction='ignore',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def parse_bool(value):
    v=str(value).strip().lower()
    if v in ('true','1','t'):return True
    if v in ('false','0','f'):return False
    raise ValueError('Unexpected strict-significance flag: '+repr(value))

def ref_gene_count(directory):
    fp=directory/'03_gene_variant_summary.tsv'
    if not fp.is_file(): raise FileNotFoundError('Missing reference gene table: '+str(fp))
    names=[r['GENE'] for r in read_rows(fp)]
    if len(names)!=len(set(names)) or not names:
        raise ValueError('Invalid or duplicate GENE entries in '+str(fp))
    return len(names)

def fig5a(bt_dir,qt_dir,out,allow_flag_mismatch=False):
    # Follow the original Figure 5a plotting script: within-gene corrected
    # score is the MAX across all eligible phenotypes; within-gene corrected
    # significant gene-trait points come from PASS_HIERARCHICAL_BONF.
    per_gene={}
    significant=[]
    by_mode={}
    for mode,directory in [('BT',bt_dir),('QT',qt_dir)]:
        nref=ref_gene_count(directory)
        threshold=-math.log10(.05/nref)
        p=directory/'05_gene_best_corrected.tsv'
        if not p.is_file():raise FileNotFoundError('Missing final 05 association table: '+str(p))
        by_mode[mode]={'n_reference_genes':nref,'bonferroni_neg_log10p':threshold}
        usable=0
        strict_count=0
        for r in read_rows(p):
            pheno=r.get('PHENO','').strip()
            if mode=='QT' and pheno in ('bl_hgb','rare_QT2_bl_hgb'): continue
            gene=r.get('GENE','').strip()
            try:
                chrom=int(str(r['CHROM']).replace('chr',''))
                pos=int(float(r['GENPOS']))
                z=float(r['GENE_BONF_LOG10P'])
            except (ValueError,KeyError,TypeError):
                continue
            if not gene or not pheno or not 1<=chrom<=22 or pos<=0 or not math.isfinite(z) or z<0:
                continue
            flag=parse_bool(r['PASS_HIERARCHICAL_BONF'])
            if flag!=(z>=threshold-1e-10) and not allow_flag_mismatch:
                raise ValueError(f'{mode}/{gene}/{pheno}: significance flag and threshold disagree; check original Fig5a plot settings')
            usable+=1
            row=per_gene.setdefault(gene,dict(chrom=chrom,positions=[],score=-1,phenos=set()))
            if row['chrom']!=chrom:raise ValueError(f'Gene {gene} spans multiple CHROM values')
            row['positions'].append(pos)
            row['score']=max(row['score'],z)
            row['phenos'].add(pheno)
            if flag:
                strict_count+=1
                significant.append(dict(MODE=mode,GENE=gene,PHENO_CODE=pheno,CHROM=chrom,
                   GENPOS_GRCh38=pos,GENE_ADJ_NEG_LOG10P=z,STRICT_FLAG=1))
        by_mode[mode].update(usable_gene_trait_rows=usable,strict_gene_trait_rows=strict_count)
    offsets={};run=0
    for chr_,length in enumerate(CHROM_LENGTHS,1):
        offsets[chr_]=run;run+=length+3_000_000
    background=[]
    for gene,row in per_gene.items():
        chrom=row['chrom']
        pos=int(statistics.median(row['positions']))  # same median and int as Fig5a plotting script
        background.append(dict(GENE=gene,CHROM=chrom,GENPOS_GRCh38=pos,
              GENE_ADJ_NEG_LOG10P=row['score'],N_TESTED_PHENOTYPES=len(row['phenos']),
              PLOT_X=offsets[chrom]+pos,PLOT_COLOR='#b4c1c6' if chrom%2 else '#7f969e'))
    background.sort(key=lambda r:(r['CHROM'],r['GENPOS_GRCh38'],r['GENE']))
    by_gene=defaultdict(list)
    for s in significant:by_gene[s['GENE']].append(s)
    for gene,items in by_gene.items():
        items.sort(key=lambda x:(x['MODE'],x['PHENO_CODE']))
        chrom=items[0]['CHROM']
        n=len(items)
        for i,r in enumerate(items):
            delta=(0 if n==1 else (-.005+.01*i/(n-1))*CHROM_LENGTHS[chrom-1])
            r['PLOT_X']=offsets[chrom]+r['GENPOS_GRCh38']+delta
            r['PLOT_MARKER']='circle' if r['MODE']=='BT' else 'diamond'
    significant.sort(key=lambda r:(r['CHROM'],r['GENPOS_GRCh38'],r['GENE'],r['MODE'],r['PHENO_CODE']))
    write_rows(out/'Fig5a_background_all_genes.tsv',
        ['GENE','CHROM','GENPOS_GRCh38','GENE_ADJ_NEG_LOG10P','N_TESTED_PHENOTYPES','PLOT_X','PLOT_COLOR'],background)
    write_rows(out/'Fig5a_significant_gene_trait_markers.tsv',
        ['MODE','GENE','PHENO_CODE','CHROM','GENPOS_GRCh38','GENE_ADJ_NEG_LOG10P','STRICT_FLAG','PLOT_X','PLOT_MARKER'],significant)
    by_mode['total_background_genes']=len(background)
    by_mode['total_strict_pairs']=len(significant)
    by_mode['total_strict_genes']=len(by_gene)
    print(f'[Fig5a] {len(background)} background genes; {len(significant)} strict markers; {len(by_gene)} strict genes')
    if (len(background),len(significant),len(by_gene))!=(17275,23,14):
        print('[CHECK] Counts differ from the last figure (17275 / 23 / 14); confirm which Fig5a inputs were used.',file=sys.stderr)
    return by_mode

def fig5b(plot_data,out):
    if not plot_data.is_file():raise FileNotFoundError('Fig5b exact drawing data not found: '+str(plot_data))
    data=list(read_rows(plot_data))
    required={'MODE','GENE','PHENO_CODE','BETA','SE','EST','LO','HI','SCALE'}
    if not data or not required.issubset(data[0]):
        raise ValueError('Fig5b plotting TSV does not have the original figure data fields')
    used=set()
    for i,r in enumerate(data,1):
        mode=r['MODE']
        if mode not in ('BT','QT'):raise ValueError('Unexpected MODE in forest input')
        if str(r['PHENO_CODE']).lower().endswith('bl_hgb'):raise ValueError('HGB should not occur in published Fig5b')
        key=(mode,r['GENE'],r['PHENO_CODE'])
        if key in used:raise ValueError('Duplicate gene–trait point in forest source')
        used.add(key)
        est,lo,hi=[float(r[k]) for k in ['EST','LO','HI']]
        if not lo<=est<=hi:raise ValueError(f'Invalid CI at row {i}')
        if mode=='BT' and not all(x>0 for x in (est,lo,hi)):raise ValueError('Nonpositive OR / CI')
    cols=['PLOT_ROW']+list(data[0].keys())
    rows=[dict(PLOT_ROW=i,**r) for i,r in enumerate(data,1)]
    write_rows(out/'Fig5b_effect_estimates_exact_plot.tsv',cols,rows)
    print(f'[Fig5b] {len(data)} plotted estimates; BT={sum(r["MODE"]=="BT" for r in data)}, QT={sum(r["MODE"]=="QT" for r in data)}')
    return {'plot_rows':len(data),'source_tsv':str(plot_data)}

def geo_reader(geo,filename):
    if geo.is_dir():
        p=geo/filename
        if not p.is_file():raise FileNotFoundError(str(p))
        return list(read_rows(p))
    if geo.is_file() and geo.suffix=='.zip':
        with zipfile.ZipFile(geo) as z:
            matches=[n for n in z.namelist() if n==filename or n.endswith('/'+filename)]
            if len(matches)!=1:raise ValueError(f'Expected exactly one {filename} in {geo}')
            from io import StringIO
            return list(csv.DictReader(StringIO(z.read(matches[0]).decode('utf-8-sig')),delimiter='\t'))
    raise FileNotFoundError(f'Geography directory or zip not found: {geo}')

def fig5c(geo,out):
    rates=geo_reader(geo,'05_gene_region_carrier_rates.tsv')
    tests=geo_reader(geo,'07_regional_tests.tsv')
    tests={(r['GENE'],r['GROUPING']):r for r in tests}
    rate_map={(r['GENE'],r['GROUPING'],r['REGION']):r for r in rates}
    cells=[];gene_tests=[]
    for gene in FIG5C_GENES:
        t=tests[(gene,'REGION5')]
        n_total=int(t['N_ELIGIBLE']);c_total=int(t['N_CARRIERS'])
        pooled=c_total/n_total
        gene_tests.append(dict(GENE=gene,N_ELIGIBLE=n_total,N_CARRIERS=c_total,
            CHI2=float(t['CHI2']),N_PERM=int(t['N_PERM']),PERM_P=float(t['PERM_P']),FDR_Q=float(t['FDR_BH'])))
        for region in ORDER5:
            r=rate_map[(gene,'REGION5',region)]
            n=int(r['N_CALLED']);c=int(r['N_CARRIERS'])
            rate=float(r['CARRIER_RATE'])
            if abs(rate-c/n)>1e-10:raise ValueError(f'Carrier rate mismatch: {gene}/{region}')
            rel=rate/pooled
            cells.append(dict(GENE=gene,REGION=region,N_CALLED=n,N_CARRIERS=c,
               CARRIER_RATE=rate,CARRIER_RATE_PERCENT=100*rate,POOLED_RATE=pooled,
               CARRIER_RATE_RATIO=rel,LOG2_REGION_OVER_POOLED=math.log2(rel) if rel>0 else '',
               N_SELECTED_VARIANTS=int(r['N_SELECTED_VARIANTS']),PERM_P=float(t['PERM_P']),FDR_Q=float(t['FDR_BH'])))
        if sum(x['N_CARRIERS'] for x in cells if x['GENE']==gene)!=c_total:
            raise ValueError('Regional carriers do not sum to pooled total for '+gene)
    write_rows(out/'Fig5c_heatmap_cells.tsv',
        ['GENE','REGION','N_CALLED','N_CARRIERS','CARRIER_RATE','CARRIER_RATE_PERCENT','POOLED_RATE',
         'CARRIER_RATE_RATIO','LOG2_REGION_OVER_POOLED','N_SELECTED_VARIANTS','PERM_P','FDR_Q'],cells)
    write_rows(out/'Fig5c_gene_permutation_tests.tsv',
        ['GENE','N_ELIGIBLE','N_CARRIERS','CHI2','N_PERM','PERM_P','FDR_Q'],gene_tests)
    print('[Fig5c] 20 cells, 4 five-region tests')
    return {'cells':len(cells),'genes':len(gene_tests),'geo_source':str(geo)}

def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--root',default=str(Path('rare_analysis')))
    p.add_argument('--panels',choices=['a','b','c','ab','ac','bc','abc'],default='abc')
    p.add_argument('--bt-dir',default=None,help='BT stats directory with 05/03 files')
    p.add_argument('--qt-dir',default=None,help='QT stats directory with 05/03 files')
    p.add_argument('--fig5b-data',default=None,help='EXACT Fig5b_plot_data.tsv from the FINAL forest plot run')
    p.add_argument('--geo',default=None,help='Directory rare_geo_carriers or previous rare_geo_carriers.zip')
    p.add_argument('--out-dir',default=None)
    p.add_argument('--allow-flag-mismatch',action='store_true',help='Only after auditing the final manuscript significance criterion')
    args=p.parse_args()
    root=Path(args.root).expanduser()
    out=Path(args.out_dir).expanduser() if args.out_dir else root/'Figure5_SourceData'
    out.mkdir(parents=True,exist_ok=True)
    meta={'notes':['Fig5a gene positions are REGENIE representative positions, not gene boundaries.',
      'Fig5b is copied ONLY from the final plotted numerical table; no beta or OR is reconstructed from unrelated omnibus hits.',
      'Fig5c rates are unadjusted region-specific carrier rates, not adjusted risk estimates.',
      'Source data contain no individual-level sample records.']}
    if 'a' in args.panels:
        bt=Path(args.bt_dir).expanduser() if args.bt_dir else root/'regenie_step2_BT_stats_v2_strict_clean'
        qt=Path(args.qt_dir).expanduser() if args.qt_dir else root/'regenie_step2_QT_stats_v2_strict_clean'
        meta['Fig5a']=fig5a(bt,qt,out,args.allow_flag_mismatch)
    if 'b' in args.panels:
        if not args.fig5b_data:
            p.error('--fig5b-data is required for panel b: point to final Fig5b_plot_data.tsv')
        meta['Fig5b']=fig5b(Path(args.fig5b_data).expanduser(),out)
    if 'c' in args.panels:
        geo=Path(args.geo).expanduser() if args.geo else root/'rare_geo_carriers'
        meta['Fig5c']=fig5c(geo,out)
    with open(out/'SOURCE_DATA_AUDIT.json','w',encoding='utf-8') as f:
        json.dump(meta,f,indent=2,ensure_ascii=False)
    print('[DONE]',out)

if __name__=='__main__':main()
