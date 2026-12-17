#!/usr/bin/env python3
# Tabulate gene and variant annotations

"""CHARLS Fig5 supplement: reproducible TSV tables (Python standard library only).

No Genos; never infer REF/ALT from PLINK CHR_POS_ALT_REF IDs.
Examples:
  # Only Sx1: strictly significant gene-trait associations, requires BT/QT 05 files only.
  python 03_tabulate_gene_and_variant_annotations.py --tables 1 --root ./rare_analysis \
      --out-dir ./rare_analysis/rare_supp_tables
  # Only Sx2 and Sx3: requires VEP master only (raw variant counts optional).
  python 03_tabulate_gene_and_variant_annotations.py --tables 2,3 --vep 01_all_2115_integrated.tsv \
      --out-dir rare_supp_tables
  # Only Sx4: requires regional output directory/zip only.
  python 03_tabulate_gene_and_variant_annotations.py --tables 4 --geo rare_geo_carriers.zip \
      --out-dir rare_supp_tables

Default --tables all retains original behavior. Explicit selections fail on missing
mandatory inputs instead of silently producing incomplete requested tables.
Nothing is silently substituted for missing strict association summaries.
"""
from __future__ import annotations
import argparse,csv,io,json,math,re,sys,zipfile
from collections import Counter,defaultdict
from pathlib import Path

FIELDS = ['GRCh38_VARIANT','PLINK_ORIGINAL_ID','CHR','POS','REF','ALT','GENE',
'CATEGORIES','VEP_CONSEQUENCE','VEP_IMPACT','snpeff_Consequence','snpeff_IMPACT',
'VEP_TRANSCRIPT','HGVSc','HGVSp','MANE','CANONICAL','CHARLS_AC','CHARLS_AF',
'PREVIOUS_DATABASE_LABEL','PREVIOUS_CHARLS_ONLY','VEP_NEW_PUBLIC_HIT',
'VEP_PUBLIC_RESOURCES','gnomAD_exomes_AF','gnomAD_genomes_AF','AoU_gvs_all_af',
'ClinVar','ClinVar_CLNSIG','ClinVar_CLNREVSTAT','ALPHAMISSENSE_CLASS',
'ALPHAMISSENSE_SCORE','REVEL_SCORE','CADD_PHRED','SPLICEAI_MAX_DS',
'SpliceAI_pred_DS_AG','SpliceAI_pred_DS_AL','SpliceAI_pred_DS_DG','SpliceAI_pred_DS_DL',
'MATCH_BEST_MASK_FUNCTIONAL_CATEGORY','GENE_ASSOCIATED_TRAITS',
'N_ALPHA_REVEL_CADD_THRESHOLDS','SNPEFF_VEP_CONSEQUENCE_DIFF','SNPEFF_VEP_IMPACT_DIFF']

def fail(msg): raise ValueError(msg)
def normbool(v): return str(v).strip().lower() in {'true','yes','1','t'}
def num(v,default=None):
    try:
        if v is None or str(v).strip().lower() in {'','na','nan','none','.'}:return default
        x=float(v)
        return x if math.isfinite(x) else default
    except (ValueError,TypeError):return default

def read_tsv(path,required=()):
    p=Path(path)
    if not p.is_file():raise FileNotFoundError(p)
    with p.open(encoding='utf-8-sig',newline='') as f:
        r=csv.DictReader(f,delimiter='\t')
        missing=set(required)-set(r.fieldnames or ())
        if missing:fail(f'{p} missing columns: {sorted(missing)}')
        return list(r),list(r.fieldnames or [])

def write_tsv(path,rows,cols):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,delimiter='\t',fieldnames=cols,extrasaction='ignore',lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:convert(r.get(k,'')) for k in cols})
    print(f'[WRITE] {path.name}: {len(rows)} rows, {len(cols)} columns')

def convert(x):
    if x is None:return ''
    if isinstance(x,float) and not math.isfinite(x):return ''
    return x

def source_geo(geo,name):
    """Read from analysis output directory or original rare_geo_carriers.zip."""
    if not geo:return None
    p=Path(geo)
    if p.is_dir():
        q=p/name
        if not q.exists():fail(f'Geographic table missing: {q}')
        return read_tsv(q)[0]
    if not p.exists():raise FileNotFoundError(p)
    if not zipfile.is_zipfile(p):fail(f'--geo must be output directory or .zip: {p}')
    with zipfile.ZipFile(p) as z:
        matches=[n for n in z.namelist() if n.endswith('/'+name) or n==name]
        if len(matches)!=1:fail(f'{name} missing/ambiguous in {p}: {matches}')
        with z.open(matches[0]) as f:
            r=csv.DictReader(io.TextIOWrapper(f,encoding='utf-8-sig'),delimiter='\t')
            return list(r)

def read_qtls(paths):
    output=[];seen=set()
    for typ,path in paths:
        if not path:continue
        data,_=read_tsv(path,['variantId','geneSymbol','tissueSiteDetailId','pValue'])
        for x in data:
            m=re.fullmatch(r'chr([^_]+)_(\d+)_([ACGT]+)_([ACGT]+)_b38',x['variantId'])
            if not m:
                fail('Cannot normalize GTEx ID '+str(x['variantId'])+'; do not guess alleles')
            c,pos,ref,alt=m.groups();site=f'{c}_{pos}_{ref}_{alt}'
            key=(typ,site,x['geneSymbol'],x['tissueSiteDetailId'],x.get('phenotypeId',''))
            if key in seen:continue
            seen.add(key)
            output.append({'QTL_TYPE':typ,'GRCh38_VARIANT':site,'RSID':x.get('snpId',''),
             'GENE':x['geneSymbol'],'TISSUE':x['tissueSiteDetailId'],
             'GTEX_PHENOTYPE_ID':x.get('phenotypeId',''),'P_VALUE':x.get('pValue',''),
             'NORMALIZED_EFFECT_SIZE':x.get('nes',''),'SLOPE':x.get('slope',''),
             'MAF':x.get('maf',''),'DATASET':x.get('datasetId','')})
    return sorted(output,key=lambda x:(x['QTL_TYPE'],x['GENE'],x['GRCh38_VARIANT'],x['TISSUE']))

def do_vep(vep_path,raw_path,qtls,out,report,write_s2=True,write_s3=True):
    data,headers=read_tsv(vep_path,['GRCh38_VARIANT','PLINK_ORIGINAL_ID','REF','ALT','GENE','PREVIOUS_CHARLS_ONLY','CHARLS_AC'])
    if len(data)!=len({x['GRCh38_VARIANT'] for x in data}):fail('VEP master has duplicate standardized variant keys')
    if not data:fail('VEP integrated table is empty')
    qidx=defaultdict(lambda:defaultdict(set))
    for q in qtls:
        qidx[q['GRCh38_VARIANT']][q['QTL_TYPE']].add((q['GENE'],q['TISSUE']))
    sites={x['GRCh38_VARIANT'] for x in data}
    for q in qtls:q['MASTER_VARIANT_MATCH']='YES' if q['GRCh38_VARIANT'] in sites else 'NO'
    for x in data:
        if not all(re.fullmatch(r'[ACGT]+',str(x.get(a,''))) for a in ['REF','ALT']):
            fail(f'Invalid verified REF/ALT: {x["GRCh38_VARIANT"]}')
        x['N_GTEX_EQTL_GENE_TISSUE']=len(qidx[x['GRCh38_VARIANT']].get('eQTL',set())) if qtls else ''
        x['N_GTEX_SQTL_GENE_TISSUE']=len(qidx[x['GRCh38_VARIANT']].get('sQTL',set())) if qtls else ''
        rawcnt=int(num(x.get('N_ALPHA_REVEL_CADD_THRESHOLDS',''),0))
        x['MISSENSE_PREDICTION_SUPPORT_N']=rawcnt if x.get('CATEGORIES')=='missense' else ''
        x['COMPATIBLE_WITH_SIGNIFICANT_MASK_CATEGORY']=x.get('MATCH_BEST_MASK_FUNCTIONAL_CATEGORY','')
        x['DATABASE_ABSENT_ORIGINAL_RELEASES']=x.get('PREVIOUS_CHARLS_ONLY','')
        x['AC_AF_SOURCE_NOTE']='Original CHARLS annotation; not recalculated in 13,910-person regional subset'
    raw_gene=Counter();total_raw=None
    if raw_path:
        raw,_=read_tsv(raw_path,['VARIANT_IDS','GENES'])
        total_raw=len(raw)
        for x in raw:
            gs=re.split(r'[;,|]',str(x['GENES']))
            for g in set(t.strip() for t in gs if t.strip()):raw_gene[g]+=1
        report['RAW_VARIANT_RECORDS']=total_raw
    counts=defaultdict(Counter)
    for x in data:
        g=x['GENE'];c=counts[g];c['VERIFIED']+=1
        if normbool(x['PREVIOUS_CHARLS_ONLY']):
            c['ABSENT']+=1
            if num(x['CHARLS_AC'])==1:c['ABSENT_SINGLETON']+=1
            if x.get('CATEGORIES')=='missense':c['ABSENT_MISSENSE']+=1
            if str(x.get('VEP_IMPACT','')).upper()=='HIGH':c['ABSENT_VEP_HIGH']+=1
            if x.get('MATCH_BEST_MASK_FUNCTIONAL_CATEGORY')=='YES':c['ABSENT_MASK_CATEGORY']+=1
            n=int(num(x.get('N_ALPHA_REVEL_CADD_THRESHOLDS'),0))
            if x.get('CATEGORIES')=='missense' and x.get('MATCH_BEST_MASK_FUNCTIONAL_CATEGORY')=='YES':
                if n>=2:c['ABSENT_MISSENSE_SUPPORT2_MASK_CATEGORY']+=1
                if n>=3:c['ABSENT_MISSENSE_SUPPORT3_MASK_CATEGORY']+=1
        c['CATEGORY_'+x.get('CATEGORIES','Unknown')]+=1
        if num(x['CHARLS_AC'])==1:c['SINGLETON']+=1
        if num(x['N_GTEX_EQTL_GENE_TISSUE'],0)>0:c['EQTL_SITE']+=1
        if num(x['N_GTEX_SQTL_GENE_TISSUE'],0)>0:c['SQTL_SITE']+=1
    summary=[]
    for g in sorted(counts):
        c=counts[g];n=c['VERIFIED'];nov=c['ABSENT']
        summary.append({'GENE':g,'N_CATALOG_RECORDS_RAW':raw_gene.get(g,'') if raw_path else '',
            'N_REFERENCE_VERIFIED':n,'N_ABSENT_ORIGINAL_DATABASE_RELEASES':nov,
            'PCT_ABSENT_OF_VERIFIED':round(100*nov/n,3) if n else '',
            'N_SINGLETON_ALL_VERIFIED':c['SINGLETON'],'N_ABSENT_SINGLETON':c['ABSENT_SINGLETON'],
            'N_MISSENSE':c['CATEGORY_missense'],'N_SYNONYMOUS':c['CATEGORY_synonymous'],
            'N_LOF':c['CATEGORY_LoF'],'N_SPLICE_REGION':c['CATEGORY_splice_region'],
            'N_INFRAME':c['CATEGORY_inframe'],'N_ABSENT_MISSENSE':c['ABSENT_MISSENSE'],
            'N_ABSENT_VEP_HIGH_IMPACT':c['ABSENT_VEP_HIGH'],
            'N_ABSENT_MATCH_BEST_MASK_CATEGORY':c['ABSENT_MASK_CATEGORY'],
            'N_ABSENT_MISSENSE_SCORE2_AND_MASK_CATEGORY':c['ABSENT_MISSENSE_SUPPORT2_MASK_CATEGORY'],
            'N_ABSENT_MISSENSE_SCORE3_AND_MASK_CATEGORY':c['ABSENT_MISSENSE_SUPPORT3_MASK_CATEGORY'],
            'N_SITES_GTEX_EQTL':c['EQTL_SITE'] if qtls else '',
            'N_SITES_GTEX_SQTL':c['SQTL_SITE'] if qtls else ''})
    if write_s2:
        s2cols=list(summary[0])
        write_tsv(out/'Sx2_14_gene_allelic_diversity.tsv',summary,s2cols)
    if write_s3:
        cols=[k for k in FIELDS if k in headers and not k.startswith('GENOS')]
        cols += ['DATABASE_ABSENT_ORIGINAL_RELEASES','COMPATIBLE_WITH_SIGNIFICANT_MASK_CATEGORY','MISSENSE_PREDICTION_SUPPORT_N','N_GTEX_EQTL_GENE_TISSUE','N_GTEX_SQTL_GENE_TISSUE','AC_AF_SOURCE_NOTE']
        write_tsv(out/'Sx3_2115_site_functional_annotations.tsv',data,cols)
    report['VEP_SITE_ROWS']=len(data);report['GENE_COUNT']=len(counts)
    report['DATABASE_ABSENT_VERIFIED']=sum(c['ABSENT'] for c in counts.values())
    report['DB_ABSENT_SINGLETON']=sum(c['ABSENT_SINGLETON'] for c in counts.values())
    report['PRIORITIZED_SCORE2_AND_CATEGORY']=sum(c['ABSENT_MISSENSE_SUPPORT2_MASK_CATEGORY'] for c in counts.values())
    report['PRIORITIZED_SCORE3_AND_CATEGORY']=sum(c['ABSENT_MISSENSE_SUPPORT3_MASK_CATEGORY'] for c in counts.values())
    if raw_path and report['RAW_VARIANT_RECORDS']!=2117:report['WARN_RAW_RECORD_COUNT']='Expected 2117 from prior manuscript; check source version'
    return data,summary

def do_geo(geo,master,out,report,top_n=5,write_s4=True,write_s4b=True):
    """Read only the regional input TSV files needed by selected tables."""
    if not geo:return
    tests=source_geo(geo,'07_regional_tests.tsv')
    gd=source_geo(geo,'04_gene_carrier_counts.tsv') if write_s4 else []
    rates=source_geo(geo,'05_gene_region_carrier_rates.tsv') if write_s4 else []
    acs=source_geo(geo,'06_variant_region_allele_counts.tsv') if write_s4b else []
    eligible=source_geo(geo,'03_variant_eligibility.tsv') if write_s4b else []
    gc={x['GENE']:x for x in gd}; tc={(x['GENE'],x['GROUPING']):x for x in tests}
    audit=[]
    if write_s4 and len(gc)!=14:audit.append(f'Geographic gene count {len(gc)}, expected 14')
    trows=[]
    for r in rates:
        g=r['GENE'];grp=r['GROUPING'];k=(g,grp);ts=tc.get(k,{})
        d={'GENE':g,'GROUPING':grp,'REGION':r['REGION'],
           'N_VALID_GENOTYPED_IN_REGION':r['N_CALLED'],
           'N_GENE_RARE_FUNCTIONAL_CARRIERS':r['N_CARRIERS'],
           'REGION_CARRIER_RATE':r['CARRIER_RATE'],
           'N_GENE_CARRIERS_ALL_REGIONS':gc.get(g,{}).get('N_CARRIERS',''),
           'N_SELECTED_VARIANTS_IN_GENE':gc.get(g,{}).get('N_SELECTED_VARIANTS',''),
           'ELIGIBLE_FOR_REGION_TEST_50':gc.get(g,{}).get('TEST_ELIGIBLE_50',''),
           'REGION_OMNIBUS_PERM_P':ts.get('PERM_P',''),
           'REGION_OMNIBUS_FDR_Q':ts.get('FDR_BH',''),
           'N_PERMUTATIONS':ts.get('N_PERM','')}
        trows.append(d)
    if write_s4:
        if not trows:fail('No geographic regional rows')
        order={'REGION5':0,'REGION3':1}
        regi={'North':0,'East':1,'Central':2,'Southwest':3,'Lingnan':4,'South':5}
        trows.sort(key=lambda x:(x['GENE'],order.get(x['GROUPING'],9),regi.get(x['REGION'],9)))
        write_tsv(out/'Sx4_regional_gene_carrier_rates.tsv',trows,list(trows[0]))
    if not write_s4b:
        report['GEO_GENES']=len(gc)
        report['GEO_TESTED_GENES_REGION5']=len({x['GENE'] for x in tests if x['GROUPING']=='REGION5'})
        report['GEO_FDR_LT005_GENES_REGION5']=sorted({x['GENE'] for x in tests if x['GROUPING']=='REGION5' and num(x['FDR_BH'],1)<0.05})
        report['GEO_REGION_ROWS']=len(trows)
        report['GEO_WARNINGS']=audit
        return
    m_by_id=defaultdict(list)
    for x in master:m_by_id[x['PLINK_ORIGINAL_ID']].append(x)
    elig={ (x['GENE'],x['VARIANT_ID']):x for x in eligible }
    tgenes={x['GENE'] for x in tests if x['GROUPING']=='REGION5' and num(x['FDR_BH'],1)<0.05}
    chosen=defaultdict(list)
    for x in acs:
        g=x['GENE'];vid=x['VARIANT_ID']
        if g not in tgenes:continue
        if (g,vid) not in elig or not normbool(elig[(g,vid)]['IN_PRIMARY_MASK']): continue
        ac=num(x['ALT_AC'],0)
        if ac<=0:continue
        z=dict(x)
        z['PVAR_REF']=elig[(g,vid)].get('PVAR_REF','')
        z['PVAR_ALT']=elig[(g,vid)].get('PVAR_ALT','')
        z['CATEGORIES']=elig[(g,vid)].get('CATEGORIES','')
        mm=[t for t in m_by_id.get(vid,[]) if t['GENE']==g]
        if len(mm)==1:
            z['GRCh38_VARIANT']=mm[0]['GRCh38_VARIANT']
            z['DATABASE_ABSENT_ORIGINAL_RELEASES']=mm[0]['PREVIOUS_CHARLS_ONLY']
            z['VEP_CONSEQUENCE']=mm[0]['VEP_CONSEQUENCE']
        else:
            z['GRCh38_VARIANT']=f"{elig[(g,vid)]['CHR']}_{elig[(g,vid)]['POS']}_{z['PVAR_REF']}_{z['PVAR_ALT']}"
            z['DATABASE_ABSENT_ORIGINAL_RELEASES']='';z['VEP_CONSEQUENCE']=''
        z['NOTE']='Descriptive ALT copy counts; no locus-specific association/selection inference'
        chosen[g].append(z)
    drows=[]
    for g in sorted(chosen):
        candidates=sorted(chosen[g],key=lambda x:(-num(x['ALT_AC'],0), x['VARIANT_ID']))[:top_n]
        for rank,x in enumerate(candidates,1):
            x['RANK_BY_ALT_AC_WITHIN_GENE']=rank;drows.append(x)
    if drows:
        print_cols=['GENE','RANK_BY_ALT_AC_WITHIN_GENE','GRCh38_VARIANT','VARIANT_ID','PVAR_REF','PVAR_ALT',
          'CATEGORIES','VEP_CONSEQUENCE','DATABASE_ABSENT_ORIGINAL_RELEASES','ALT_AC','N_CARRIERS',
          'N_REGIONS_WITH_ALT','PREDOMINANT_REGION','PREDOMINANT_REGION_ALT_FRACTION',
          'AC_North','AC_East','AC_Central','AC_Southwest','AC_Lingnan','NOTE']
        write_tsv(out/'Sx4b_top_regional_variants_descriptive.tsv',drows,print_cols)
    if write_s4:report['GEO_GENES']=len(gc)
    report['GEO_TESTED_GENES_REGION5']=len({x['GENE'] for x in tests if x['GROUPING']=='REGION5'})
    report['GEO_FDR_LT005_GENES_REGION5']=sorted(tgenes)
    if write_s4:report['GEO_REGION_ROWS']=len(trows)
    report['GEO_WARNINGS']=audit

def load_label_map(path):
    if not path:return {}
    rows,cols=read_tsv(path)
    if {'MODE','PHENO','SHORT_LABEL'}.issubset(cols):return {(x['MODE'],x['PHENO']):x['SHORT_LABEL'] for x in rows}
    return {}

def do_assoc(root,bt,qt,labels,out,report):
    expected=[Path(bt) if bt else root/'regenie_step2_BT_stats_v2_strict_clean/05_gene_best_corrected.tsv',
      Path(qt) if qt else root/'regenie_step2_QT_stats_v2_strict_clean/05_gene_best_corrected.tsv']
    missing=[str(p) for p in expected if not p.is_file()]
    if missing:
        report['Sx1_STATUS']='NOT_GENERATED_MISSING_05'
        report['Sx1_REQUIRED_INPUTS']=missing
        print('[WARN] Sx1 requires BOTH current BT/QT 05_gene_best_corrected.tsv files; no old table will be substituted')
        for p in missing:print('       '+p)
        return
    colmap=load_label_map(labels)
    output=[];found={};columns_by_mode={}
    extra_cols=['BEST_TEST','BEST_MASK','BEST_FREQ','BEST_ID','MASK','TEST','BEST_TEST_NAME','BEST_MASK_NAME','N','N_SAMPLES','N_VARIANTS','N_VAR','N_CARRIERS','BEST_P','P','LOG10P','BETA','SE']
    for mode,p in [('BT',expected[0]),('QT',expected[1])]:
        with p.open(encoding='utf-8-sig',newline='') as f:
            r=csv.DictReader(f,delimiter='\t')
            must={'GENE','PHENO','PASS_HIERARCHICAL_BONF','GENE_BONF_LOG10P'}
            miss=must-set(r.fieldnames or [])
            if miss:fail(f'{p} missing {sorted(miss)}')
            avail=set(r.fieldnames or [])
            columns_by_mode[mode]=[k for k in extra_cols if k in avail]
            for x in r:
                ph=x['PHENO'].strip();gene=x['GENE'].strip()
                if mode=='QT' and (ph in {'bl_hgb','rare_QT2_bl_hgb'} or ph.endswith('_bl_hgb')):continue
                flag=x['PASS_HIERARCHICAL_BONF'].strip().lower()
                if flag not in {'1','true','t','0','false','f'}:fail(f'Invalid strict significance flag for {gene}, {ph}: {flag}')
                if flag not in {'1','true','t'}:continue
                k=(mode,ph,gene)
                if k in found:fail('Duplicate significant gene–trait pair '+str(k))
                found[k]=1
                zz=num(x.get('GENE_BONF_LOG10P'))
                if zz is None or zz<0:fail('Significant pair lacks adjusted Z '+str(k))
                y={'GENE':gene,'MODE':mode,'PHENO':ph,
                 'PHENOTYPE_DISPLAY':colmap.get((mode,ph),''),
                 'CHROM':x.get('CHROM',''),'GENPOS':x.get('GENPOS',''),
                 'GENE_BONF_NEG_LOG10_P':x['GENE_BONF_LOG10P'],
                 'GENE_BONF_P_APPROX': f'{10**(-zz):.6g}' if zz<300 else f'<1e-300',
                 'PASS_HIERARCHICAL_BONF':'TRUE'}
                for k1 in extra_cols:y[k1]=x.get(k1,'')
                output.append(y)
    output.sort(key=lambda x:(x['GENE'],x['MODE'],x['PHENO']))
    cols=['GENE','MODE','PHENO','PHENOTYPE_DISPLAY','CHROM','GENPOS',
          'GENE_BONF_NEG_LOG10_P','GENE_BONF_P_APPROX','PASS_HIERARCHICAL_BONF']
    cols +=[x for x in extra_cols if any(x in v for v in columns_by_mode.values())]
    write_tsv(out/'Sx1_strict_gene_trait_associations.tsv',output,cols)
    report['Sx1_STATUS']='GENERATED';report['Sx1_PAIRS']=len(output)
    report['Sx1_GENES']=len({x['GENE'] for x in output})
    report['Sx1_SOURCE_COLUMNS']=columns_by_mode
    report['Sx1_COUNT_CHECK']='PASS' if (report['Sx1_GENES'],len(output))==(14,23) else 'REVIEW: differs from expected 14/23'
    if report['Sx1_COUNT_CHECK']!='PASS':print('[WARN] Sx1 association count differs from final Figure 5; inspect source versions')

def parse_tables(values):
    """Accept --tables 1,2,4b / --tables 1 2 4b / --tables all."""
    allowed={'1','2','3','4','4b','5'}
    tokens=[]
    for item in values:
        tokens.extend(t.strip().lower().removeprefix('sx') for t in item.split(','))
    if not tokens or any(not t for t in tokens):
        fail('--tables must contain at least one table number')
    if 'all' in tokens:
        if len(tokens)!=1:fail('--tables all must not be combined with other table numbers')
        return allowed.copy(),True
    invalid=set(tokens)-allowed
    if invalid:fail('Unknown table(s): '+', '.join(sorted(invalid))+'; choose 1,2,3,4,4b,5,all')
    return set(tokens),False

def main():
    p=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--tables','--table',nargs='+',default=['all'],metavar='TABLE',
                   help='Tables to produce: 1,2,3,4,4b,5 or all. Examples: --tables 1 / --tables 2,3 / --tables 1 4 4b; default all')
    p.add_argument('--root',type=Path,default=Path('rare_analysis'))
    p.add_argument('--vep',type=Path,default=None,
                   help='VEP review 01_all_2115_integrated.tsv; needed for Sx2/Sx3, optional annotation for Sx4b/Sx5')
    p.add_argument('--raw-variants',type=Path,default=None,
                   help='Original 04_unique_variants_anno.tsv for original 2117 record counts ONLY; never use its REF/ALT')
    p.add_argument('--geo',type=Path,default=None,
                   help='rare_geo_carriers output folder or rare_geo_carriers.zip; needed for Sx4/Sx4b')
    p.add_argument('--eqtl',type=Path,default=None,help='GTEx v8 eQTL records; needed for Sx5 unless --sqtl supplied')
    p.add_argument('--sqtl',type=Path,default=None,help='GTEx v8 sQTL records; needed for Sx5 unless --eqtl supplied')
    p.add_argument('--bt05',type=Path,default=None,
                   help='BT 05_gene_best_corrected.tsv; default --root/regenie_step2_BT_stats_v2_strict_clean/')
    p.add_argument('--qt05',type=Path,default=None,
                   help='QT 05_gene_best_corrected.tsv; default --root/regenie_step2_QT_stats_v2_strict_clean/')
    p.add_argument('--trait-labels',type=Path,default=None,help='Optional phenotype_short_labels.tsv')
    p.add_argument('--out-dir',type=Path,required=True)
    p.add_argument('--top-regional-variants',type=int,default=5)
    a=p.parse_args()
    try:
        selected,all_mode=parse_tables(a.tables)
    except ValueError as e:
        p.error(str(e))
    # Mandatory inputs depend ONLY on selected tables, never on unused inputs.
    if (selected & {'2','3'}) and not a.vep:
        p.error('--vep is required for --tables 2 or 3')
    if (selected & {'4','4b'}) and not a.geo and not all_mode:
        p.error('--geo is required for --tables 4 or 4b')
    if '5' in selected and not (a.eqtl or a.sqtl) and not all_mode:
        p.error('--eqtl and/or --sqtl is required for --tables 5')
    if a.top_regional_variants < 1:
        p.error('--top-regional-variants must be >=1')
    if all_mode and not a.vep:
        p.error('--vep is required when --tables is all (default)')
    a.out_dir.mkdir(parents=True,exist_ok=True)
    print('[SELECT] requested tables:', ', '.join(sorted(selected)))
    print('[INFO] Unselected tables are not written; existing files in --out-dir are not deleted.')
    report={'SELECTED_TABLES':sorted(selected),
            'INPUTS':{k:str(v) if v else '' for k,v in vars(a).items() if k not in {'out_dir','top_regional_variants'}},
            'CRITICAL_NOTES':['Sx1 significance = original PASS_HIERARCHICAL_BONF from 05, never inferred from other tables',
            'Sx2/Sx3 original database release statuses are NOT redefined by newer VEP public hits',
            'Original PLINK ID = ALT_REF naming; actual REF/ALT are VEP validated fields, never inferred from ID',
            'Genos excluded','Sx4 regional ALT_AC denominators 13910 Han birth-region subset; CHARLS_AC in Sx3 is a different source/sample'],
            'WARNINGS':[]}
    # For Sx1-only, skip all VEP, QTL and regional reads.
    if '1' in selected:
        do_assoc(a.root,a.bt05,a.qt05,a.trait_labels,a.out_dir,report)
        if not all_mode and report.get('Sx1_STATUS')!='GENERATED':
            p.error('--tables 1: both final BT and QT 05_gene_best_corrected.tsv files are required')
    qtls=[]
    if (selected & {'2','3','5'}) and (a.eqtl or a.sqtl):
        qtls=read_qtls([('eQTL',a.eqtl),('sQTL',a.sqtl)])
    master=[]
    if selected & {'2','3'}:
        master,_=do_vep(a.vep,a.raw_variants,qtls,a.out_dir,report,
                        write_s2=('2' in selected),write_s3=('3' in selected))
    elif '4b' in selected and a.vep:
        # Sx4b may add known standardized annotations, but never requires a VEP file.
        master,_=read_tsv(a.vep,['GRCh38_VARIANT','PLINK_ORIGINAL_ID','GENE','PREVIOUS_CHARLS_ONLY','VEP_CONSEQUENCE'])
    if selected & {'4','4b'} and a.geo:
        do_geo(a.geo,master,a.out_dir,report,a.top_regional_variants,
               write_s4=('4' in selected),write_s4b=('4b' in selected))
    if '5' in selected and qtls:
        sites={x['GRCh38_VARIANT'] for x in master}
        for q in qtls:
            q['MASTER_VARIANT_MATCH'] = ('YES' if q['GRCh38_VARIANT'] in sites else 'NO') if master else 'NOT_CHECKED'
        z=['QTL_TYPE','GRCh38_VARIANT','RSID','GENE','TISSUE','GTEX_PHENOTYPE_ID','P_VALUE',
           'NORMALIZED_EFFECT_SIZE','SLOPE','MAF','DATASET','MASTER_VARIANT_MATCH']
        write_tsv(a.out_dir/'Sx5_GTEx_QTL.tsv',qtls,z)
        report['GTEX_EQTL_UNIQUE_VARIANTS']=len({x['GRCh38_VARIANT'] for x in qtls if x['QTL_TYPE']=='eQTL'})
        report['GTEX_SQTL_UNIQUE_VARIANTS']=len({x['GRCh38_VARIANT'] for x in qtls if x['QTL_TYPE']=='sQTL'})
        report['GTEX_UNMATCHED_VARIANTS']=sorted({x['GRCh38_VARIANT'] for x in qtls if x['MASTER_VARIANT_MATCH']=='NO'})
    (a.out_dir/'00_quality_control_report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
    print('[DONE]',a.out_dir)
    print('[COUNTS]',json.dumps({k:v for k,v in report.items() if k in {'VEP_SITE_ROWS','GENE_COUNT','DATABASE_ABSENT_VERIFIED','DB_ABSENT_SINGLETON','PRIORITIZED_SCORE2_AND_CATEGORY','PRIORITIZED_SCORE3_AND_CATEGORY','Sx1_STATUS','Sx1_PAIRS','Sx1_GENES','GEO_GENES','GEO_TESTED_GENES_REGION5','GEO_FDR_LT005_GENES_REGION5','GTEX_EQTL_UNIQUE_VARIANTS','GTEX_SQTL_UNIQUE_VARIANTS'}},ensure_ascii=False))

if __name__=='__main__':main()
