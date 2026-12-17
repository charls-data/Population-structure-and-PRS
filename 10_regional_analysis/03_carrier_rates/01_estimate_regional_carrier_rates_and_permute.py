#!/usr/bin/env python3
# Estimate regional carrier rates and permute

"""CHARLS regional rare functional variant carrier analysis (2026-10).

Example workflow in a controlled computing environment (no genome FASTA required)
  python 01_estimate_regional_carrier_rates_and_permute.py prepare --work ./rare_analysis
  python 01_estimate_regional_carrier_rates_and_permute.py inspect --metadata cohort_metadata.csv --province-col COL
  python 01_estimate_regional_carrier_rates_and_permute.py analyze --work ./rare_analysis --metadata cohort_metadata.csv \
      --province-col COL --region-map ./region_map.tsv [--ethnicity-col COL]

Key rules:
  * Never infer REF or ALT from variant ID; use PVAR REF/ALT and plink2 --export-allele.
  * Reconstruct unified functional mask from ACTUAL regenie.masks.txt + setlist/annotation;
    do not select genes/variants based on Genos/VEP scores.
  * ALT AF<=1% calculated in included region-analysis samples; allow sensitivity cutoff.
  * An individual is a gene carrier if >=1 retained variant has ALT dosage>0.
  * If a person has insufficient called genotypes for a gene mask, exclude from denominator,
    unless they are a known carrier (a positive call is conclusive).
  * Test group differences using a multivariate-hypergeometric permutation (Monte Carlo),
    adjust gene-wise p values by Benjamini-Hochberg. Optional GLM/LRT adjustment.
"""
from __future__ import annotations
import argparse, csv, json, math, os, re, shutil, subprocess, sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pandas as pd

REGIONS5 = ['North', 'East', 'Central', 'Southwest', 'Lingnan']
REGIONS3 = ['North', 'South', 'Lingnan']
NA = ['', 'NA', 'N/A', 'nan', 'None', '.', '-9', '中国大陆以外']
DEFAULT_WORK = str(Path('rare_analysis'))
# Province mapping for regional PRS summaries.
DEFAULT_REGION_MAP = str(Path(__file__).resolve().parent/'CHARLS_province_to_region5.tsv')

def fail(msg):
    raise RuntimeError(msg)

def read_meta(path):
    path = Path(path)
    # CSV has comma-delimiter; other files TSV or whitespace, preserving strings.
    if path.suffix.lower() == '.csv':
        x = pd.read_csv(path, dtype=str, keep_default_na=False)
    else:
        x = pd.read_csv(path, sep=r'\s+', engine='python', dtype=str, keep_default_na=False)
    x.columns = [str(k).lstrip('#').strip() for k in x.columns]
    if x.columns.duplicated().any(): fail(f'Duplicate metadata columns: {x.columns.tolist()}')
    return x

def resolve_iid(x, preferred):
    if preferred not in x:
        fail(f'Metadata IID column {preferred!r} not found. Available: {list(x.columns)[:100]}')
    if x[preferred].eq('').any(): fail('Metadata contains blank IID')
    if x[preferred].duplicated().any(): fail('Metadata has duplicate IID. Resolve before analysis.')
    return x

def namesuggestion(cols, fragments):
    return [k for k in cols if any(t in k.lower() for t in fragments)]

def inspect(a):
    df = read_meta(a.metadata)
    print(f'[INFO] {len(df):,} metadata rows; {len(df.columns)} columns')
    print('ALL COLUMNS:')
    print('  '+', '.join(df.columns))
    print('PROVINCE candidates:', namesuggestion(df.columns, ['province','birth','prov','出生','省份']))
    print('ETHNICITY candidates:', namesuggestion(df.columns, ['ethnic','nation','minzu','民族']))
    print('REGION candidates:', namesuggestion(df.columns, ['region','area','group','分区']))
    for col in [a.province_col, a.ethnicity_col, a.region_col]:
        if not col: continue
        if col not in df: fail(f'Column {col} not found')
        tab = df[col].value_counts(dropna=False)
        print(f'\nColumn {col}, unique={tab.size}:')
        print(tab.head(100).to_string())
    if a.province_col:
        # Show mapping coverage of the supplied PRS mapping; never overwrite it.
        mapfile=Path(a.region_map)
        if not mapfile.exists():fail(f'Region mapping not found: {mapfile}')
        m=read_region_map(mapfile)
        values=df[a.province_col].astype(str).str.strip()
        assigned=values.map(dict(zip(m.PROVINCE_RAW,m.REGION5))).fillna('')
        print(f'\n[INFO] Region mapping loaded: {mapfile}')
        print('[INFO] Mapped sample counts by REGION5:')
        print(assigned[assigned.isin(REGIONS5)].value_counts().reindex(REGIONS5,fill_value=0).to_string())
        unknown=values[~assigned.isin(REGIONS5)].value_counts()
        if len(unknown):
            print('[WARN] Province values not in provided mapping (including missing):')
            print(unknown.head(100).to_string())
            if a.template_output:
                out=Path(a.template_output);out.parent.mkdir(parents=True,exist_ok=True)
                pd.DataFrame({'PROVINCE_RAW':unknown.index,'REGION5':['']*len(unknown)}).to_csv(out,sep='\t',index=False)
                print(f'[INFO] Unmapped-value template written to {out} (does not overwrite official mapping).')
        else:
            print('[OK] All metadata birthplace values mapped to the five-region scheme.')

def read_region_map(path):
    m=pd.read_csv(path,sep='\t',dtype=str,keep_default_na=False,encoding='utf-8-sig')
    if not {'PROVINCE_RAW','REGION5'}.issubset(m):
        fail('Region map needs PROVINCE_RAW and REGION5 columns')
    m['PROVINCE_RAW']=m['PROVINCE_RAW'].str.strip()
    m['REGION5']=m['REGION5'].str.strip()
    if m.PROVINCE_RAW.eq('').any():fail('Empty province aliases in region map')
    if m.PROVINCE_RAW.duplicated().any():
        fail('Duplicate PROVINCE_RAW values in region map')
    bad=m.loc[~m.REGION5.isin(REGIONS5),['PROVINCE_RAW','REGION5']]
    if len(bad):fail(f'Invalid REGION5 labels in map: {bad.head(20).to_dict("records")}')
    return m

def read_sets(path, selected_genes):
    d={}
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):continue
            p=line.strip().split(None,3)
            if len(p)<4 or p[0] not in selected_genes:continue
            if p[0] in d:fail(f'Duplicate setlist gene {p[0]}')
            ids=[v.strip() for v in p[3].split(',') if v.strip()]
            if len(ids)!=len(set(ids)):fail(f'Duplicate variants in {p[0]} setlist')
            d[p[0]]=ids
    if set(d)!=set(selected_genes):fail(f'Genes missing from setlist: {set(selected_genes)-set(d)}')
    return d

def load_mask(path, target):
    masks={}
    for ln in open(path):
        if not ln.strip() or ln.startswith('#'):continue
        p=ln.split(None,1)
        if len(p)<2:continue
        masks[p[0]]={c.strip() for c in re.split(r'[,;\s]+',p[1].strip()) if c.strip()}
    if target not in masks:
        fail(f'Mask {target} not in {path}. Available: {masks}. Select --mask-name explicitly.')
    print(f'[INFO] Functional mask {target}: {sorted(masks[target])}')
    return masks[target]

def get_genes(sig):
    df=pd.read_csv(sig,sep='\t',dtype=str,keep_default_na=False)
    if 'GENE' not in df:fail(f'Missing GENE column in {sig}')
    genes=sorted(set(df.GENE)-{''})
    if not genes:fail('No significant genes in input')
    if len(genes)!=14:print(f'[WARN] Expected 14 genes in latest Figure 5, found {len(genes)}: {genes}')
    return genes

def read_pvar(path, wanted):
    import gzip
    op=gzip.open if str(path).endswith('.gz') else open
    sites={}; header=None
    with op(path,'rt') as f:
        for ln in f:
            if not ln.strip() or ln.startswith('##'):continue
            if ln.startswith('#CHROM'):
                header=ln.lstrip('#').rstrip('\n').split('\t')
                ix={k:header.index(k) for k in ['CHROM','POS','ID','REF','ALT']}
                continue
            if header is None:fail(f'Missing #CHROM header in {path}')
            p=ln.rstrip('\n').split('\t'); vid=p[ix['ID']]
            if vid not in wanted:continue
            if vid in sites:fail(f'Duplicate ID in PVAR {vid}')
            sites[vid]=(p[ix['CHROM']],p[ix['POS']],p[ix['REF']],p[ix['ALT']])
    return sites

def prepare(a):
    work=Path(a.work); out=Path(a.outdir or work/'rare_geo_carriers'); out.mkdir(parents=True,exist_ok=True)
    root=work/'batch_variant_QC_strict'/'batch_clean'
    pfile=Path(a.pfile or root/'rare_burden_strict_batchclean')
    ann=Path(a.annotation or root/'regenie.annotation.txt')
    sets=Path(a.setlist or root/'regenie.setlist.txt')
    masks=Path(a.masks or root/'regenie.masks.txt')
    sig=Path(a.sig or work/'significant_gene_variant_inventory_corrected'/'01_significant_gene_trait.tsv')
    pvar=Path(str(pfile)+'.pvar'); psam=Path(str(pfile)+'.psam')
    for p in [pvar,psam,Path(str(pfile)+'.pgen'),ann,sets,masks,sig]:
        if not p.exists():fail(f'Missing input file: {p}')
    genes=get_genes(sig); ss=read_sets(sets,set(genes))
    categories=load_mask(masks,a.mask_name)
    wanted={(v,g) for g,ids in ss.items() for v in ids}; chosen=defaultdict(set)
    for ln in open(ann):
        if not ln.strip() or ln.startswith('#'):continue
        p=ln.split()
        if len(p)>=3 and (p[0],p[1]) in wanted and p[2] in categories:
            chosen[(p[0],p[1])].add(p[2])
    ids=set(v for v,g in chosen)
    if not ids:fail('No setlist variants match chosen mask annotation categories; inspect masks/annotation files')
    pvars=read_pvar(pvar,ids)
    missing=ids-set(pvars)
    if missing:fail(f'{len(missing)} chosen variant IDs missing from PVAR, e.g. {sorted(missing)[:8]}')
    rows=[]
    for (vid,gene),cats in sorted(chosen.items(),key=lambda z:(z[0][1],z[0][0])):
        chrom,pos,ref,alt=pvars[vid]
        if ',' in alt:fail(f'Multiallelic variant {vid} must be split')
        rows.append({'GENE':gene,'VARIANT_ID':vid,'CHR':chrom,'POS':pos,'PVAR_REF':ref,'PVAR_ALT':alt,
                     'CATEGORIES':';'.join(sorted(cats))})
    manifest=pd.DataFrame(rows)
    manifest.to_csv(out/'variant_manifest.tsv',sep='\t',index=False)
    selected=sorted(ids)
    (out/'variant_ids.txt').write_text('\n'.join(selected)+'\n')
    with (out/'export_alt_alleles.txt').open('w') as f:
        for vid in selected:f.write(f'{vid}\t{pvars[vid][3]}\n')
    if a.skip_export:
        print(f'[INFO] Prepared manifest {len(rows)} entries, {len(ids)} distinct sites. SKIPPED PLINK export.')
        return
    if shutil.which(a.plink2) is None:fail(f'Cannot find plink2 executable: {a.plink2}')
    pre=out/'rare_geo_alt_dosages'
    cmd=[a.plink2,'--pfile',str(pfile),'--extract',str(out/'variant_ids.txt'),
         '--export','A','--export-allele',str(out/'export_alt_alleles.txt'),
         '--threads',str(a.threads),'--memory',str(a.memory),'--out',str(pre)]
    if a.keep:cmd += ['--keep',a.keep]
    print(f'[INFO] {len(genes)} genes, {len(ids)} distinct functional sites, {len(rows)} gene/site entries')
    print('[CMD]',' '.join(cmd),flush=True)
    subprocess.run(cmd,check=True)
    print('[DONE]',str(pre)+'.raw')

def merge_regions(meta,a):
    meta=resolve_iid(meta,a.iid_col).copy()
    meta['IID']=meta[a.iid_col].astype(str).str.strip()
    if a.ethnicity_col:
        if a.ethnicity_col not in meta:fail(f'Ethnicity column not found: {a.ethnicity_col}')
        mask=meta[a.ethnicity_col].astype(str).str.strip().isin([x.strip() for x in a.han_values.split(',')])
        print(f'[INFO] Ethnicity restriction: {mask.sum()} / {len(meta)} Han-matched samples')
        if mask.sum()==0:fail('Ethnicity filter yielded 0 samples: check --han-values')
        meta=meta.loc[mask].copy()
    else:
        print('[WARN] No --ethnicity-col supplied. NOT restricted to Han individuals; do not claim Han-only results.')
    if a.region_col:
        if a.region_col not in meta:fail(f'Metadata missing region column {a.region_col}')
        meta['REGION5']=meta[a.region_col].astype(str).str.strip()
    else:
        if not a.province_col:fail('Supply --region-col (existing five-region labels), or --province-col and --region-map')
        if a.province_col not in meta:fail(f'Missing province column {a.province_col}; available columns {list(meta.columns)}')
        if not a.region_map:fail('Missing --region-map; place CHARLS_province_to_region5.tsv beside script or specify mapping path')
        if not Path(a.region_map).exists():fail(f'Region map not found: {a.region_map}')
        m=read_region_map(a.region_map)
        meta['PROVINCE_RAW']=meta[a.province_col].astype(str).str.strip()
        meta['REGION5']=meta.PROVINCE_RAW.map(dict(zip(m.PROVINCE_RAW,m.REGION5))).fillna('')
        unmapped=meta.loc[~meta.REGION5.isin(REGIONS5),'PROVINCE_RAW'].value_counts()
        if len(unmapped):
            dest=Path(a.outdir or Path(a.work)/'rare_geo_carriers')
            dest.mkdir(parents=True,exist_ok=True)
            unmapped.to_csv(dest/'unmapped_provinces.tsv',sep='\t',header=['N'])
            unknown={x:n for x,n in unmapped.items() if x not in NA}
            if unknown: fail(f'Unknown mapped provinces: {unknown}. Check mapping file and unmapped_provinces.tsv')
            print(f'[WARN] Excluding {int(unmapped.sum())} samples with missing birthplace/region')
    bad=~meta.REGION5.isin(REGIONS5)
    if bad.any():
        unknown=set(meta.loc[bad,'REGION5'])-set(NA)
        if unknown: fail(f'Invalid REGION5 values: {sorted(unknown)}')
        print(f'[WARN] Excluding {bad.sum()} samples missing five-region assignment')
        meta=meta.loc[~bad].copy()
    meta['REGION3']=meta.REGION5.replace({'East':'South','Central':'South','Southwest':'South'})
    return meta

def p_bh(x):
    x=np.asarray(x,float); o=np.full(x.shape,np.nan)
    ok=np.flatnonzero(np.isfinite(x))
    if not len(ok):return o
    ids=ok[np.argsort(x[ok])]; p=x[ids]; q=np.minimum.accumulate((p*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    o[ids]=np.clip(q,0,1); return o

def monte_carlo_p(N,C,nperm,rng):
    # Under null carrier identity is exchangeable across region labels.
    N=np.asarray(N,dtype=np.int64); C=np.asarray(C,dtype=np.int64)
    if np.any(C>N) or np.any(N<=0):return np.nan,np.nan
    non=N-C
    if C.sum()==0 or non.sum()==0:return np.nan,np.nan
    # Pearson X2 from 2 x k table, evaluated without relying on SciPy.
    n=float(N.sum()); f=float(C.sum())/n
    ex_c=N*f; ex_nc=N*(1-f)
    chi=float(np.sum((C-ex_c)**2/ex_c + (non-ex_nc)**2/ex_nc))
    sims=rng.multivariate_hypergeometric(N,int(C.sum()),size=nperm)
    stat=((sims-ex_c)**2/ex_c+(N-sims-ex_nc)**2/ex_nc).sum(axis=1)
    p=(np.count_nonzero(stat>=chi-1e-10)+1)/(nperm+1)
    return float(chi),float(p)

def adjusted_region_p(dat, carrier, denom, cols, region_col):
    """Likelihood-ratio test: region + covariates versus covariates alone.

    The outcome is the gene-level carrier indicator. Numeric covariates (age,
    PCs, etc.) are continuous; sex and batch variables are categorical.
    Missing covariates are excluded from the adjusted test only.
    """
    try:
        import statsmodels.api as sm
        from scipy.stats import chi2
    except ImportError:
        return np.nan, 'statsmodels/scipy unavailable'
    x = dat.loc[denom, [region_col] + cols].copy().reset_index(drop=True)
    y = np.asarray(carrier[denom], dtype=int)
    if y.sum() < 20 or y.sum() == len(y):
        return np.nan, 'too few carriers/noncarriers'
    if x[region_col].nunique() < 2:
        return np.nan, 'one region only'
    categorical = [region_col]
    for col in cols:
        values = x[col].astype('string').str.strip()
        values = values.replace({m: pd.NA for m in NA})
        if col.lower() in {'sex', 'gender', 'batch', 'sequencing_batch'}:
            x[col] = values
            categorical.append(col)
        else:
            x[col] = pd.to_numeric(values, errors='coerce')
    complete = x.notna().all(axis=1).to_numpy()
    x = x.loc[complete].reset_index(drop=True)
    y = y[complete]
    if len(y) < 500 or y.sum() < 20 or y.sum() == len(y):
        return np.nan, 'too few complete samples/carriers'
    if x[region_col].nunique() < 2:
        return np.nan, 'one region among complete cases'
    x = pd.get_dummies(x, columns=categorical, drop_first=True, dtype=float)
    regs = [col for col in x if col.startswith(region_col + '_')]
    if not regs:
        return np.nan, 'no region indicator'
    x = x.astype(float)
    try:
        full = sm.GLM(y, sm.add_constant(x, has_constant='add'),
                      family=sm.families.Binomial()).fit(maxiter=150, disp=0)
        base = sm.GLM(y, sm.add_constant(x.drop(columns=regs), has_constant='add'),
                      family=sm.families.Binomial()).fit(maxiter=150, disp=0)
        stat = max(0.0, 2.0 * (full.llf - base.llf))
        return float(chi2.sf(stat, len(regs))), 'OK'
    except Exception as exc:
        return np.nan, 'GLM failed: ' + str(exc)[:90]

def merge_external_covariates(sample, a):
    """Join an optional stand-alone covariate file by IID, never by row order."""
    if not a.covar:
        return sample
    cols = [v.strip() for v in a.adjust_cols.split(',') if v.strip()]
    if not cols:
        fail('--covar was provided but --adjust-cols is empty; specify covariate columns')
    reserved = {'IID', 'FID', 'REGION5', 'REGION3'}
    if reserved.intersection(cols):
        fail(f'--adjust-cols cannot contain reserved columns: {sorted(reserved.intersection(cols))}')
    cv = read_meta(a.covar)
    cv = resolve_iid(cv, a.covar_iid_col).copy()
    missing = [c for c in cols if c not in cv.columns]
    if missing:
        fail(f'Covariate file is missing --adjust-cols: {missing}. Available: {list(cv.columns)}')
    cv = cv[[a.covar_iid_col] + cols].copy().rename(columns={a.covar_iid_col: 'IID'})
    cv['IID'] = cv['IID'].astype(str).str.strip()
    if cv['IID'].duplicated().any():
        fail('Duplicated IID in covariate file after stripping whitespace')
    if cv['IID'].eq('').any():
        fail('Blank IID in covariate file')
    overlapping = [c for c in cols if c in sample]
    if overlapping:
        print('[INFO] External covariate file takes precedence over metadata for columns:', overlapping)
        sample = sample.drop(columns=overlapping)
    nmatched = int(sample.IID.isin(cv.IID).sum())
    if nmatched == 0:
        fail('No sample IID overlap with covariate file; check --covar-iid-col and sample ID systems')
    sample = sample.merge(cv, how='left', on='IID', sort=False, validate='one_to_one')
    print(f'[INFO] External covariates joined by IID: {nmatched}/{len(sample)} samples')
    complete = sample[cols].astype(str).apply(lambda c: ~c.str.strip().isin(NA)).all(axis=1)
    print(f'[INFO] With nonempty values in all requested covariate columns: {int(complete.sum())}/{len(sample)}')
    if nmatched < 0.8 * len(sample):
        print('[WARN] <80% IID overlap; inspect ID mapping before interpreting adjusted tests')
    return sample

def analyze(a):
    work=Path(a.work); out=Path(a.outdir or work/'rare_geo_carriers');out.mkdir(parents=True,exist_ok=True)
    manifest=pd.read_csv(out/'variant_manifest.tsv',sep='\t',dtype=str,keep_default_na=False)
    if not {'GENE','VARIANT_ID','PVAR_ALT'}.issubset(manifest):fail('Invalid variant_manifest.tsv')
    rawpath=Path(a.raw or out/'rare_geo_alt_dosages.raw')
    if not rawpath.exists():fail(f'Missing exported dosages: {rawpath}. Run prepare first.')
    print('[INFO] Reading raw dosages, this can take a minute...',flush=True)
    raw=pd.read_csv(rawpath,sep=r'\s+',dtype={'IID':str,'FID':str},na_values=['NA','nan','-9'],low_memory=False)
    raw.columns=[str(c).lstrip('#') for c in raw.columns]
    if 'IID' not in raw:fail('PLINK .raw is missing IID')
    raw.IID=raw.IID.astype(str)
    if raw.IID.duplicated().any():fail('Duplicate IID in plink raw; need FID+IID disambiguation')
    metadata=merge_regions(read_meta(a.metadata),a)
    sample=raw[['IID','FID'] if 'FID' in raw else ['IID']].merge(metadata,on='IID',how='inner',validate='one_to_one')
    if not len(sample):fail('Zero overlap between PLINK IID and metadata IID')
    sample=merge_external_covariates(sample,a)
    if a.adjust_cols:
        acols=[c.strip() for c in a.adjust_cols.split(',') if c.strip()]
        absent=[c for c in acols if c not in sample.columns]
        if absent:fail(f'Requested --adjust-cols missing from metadata/covariate file: {absent}. Use --covar FILE if kept separately')
    inds=raw.index[raw.IID.isin(set(sample.IID))]
    # Explicitly align matrix and metadata by IID, not by row order!
    raw=raw.loc[inds].copy().reset_index(drop=True)
    sample=sample.set_index('IID').loc[raw.IID].reset_index()
    if len(sample)!=len(raw) or not np.all(sample.IID.values==raw.IID.values):fail('IID alignment check failed')
    n=len(sample)
    if n<100:fail('Too few matched samples (<100); check ID mapping')
    print('[INFO] Genotyped with valid regions and matching metadata:',n)
    if n<10000:print('[WARN] Fewer than 10k samples matched; verify sample inclusion before interpreting regional patterns')
    sample[['IID','REGION5','REGION3']].to_csv(out/'01_region_sample_membership_PRIVATE.tsv',sep='\t',index=False)
    sample.groupby('REGION5',sort=False).size().rename('N_GENOTYPED').reset_index().to_csv(out/'02_region_sample_sizes.tsv',sep='\t',index=False)
    vid_to_col={}
    for r in manifest[['VARIANT_ID','PVAR_ALT']].drop_duplicates().itertuples(index=False):
        opts=[f'{r.VARIANT_ID}_{r.PVAR_ALT}',r.VARIANT_ID]
        found=[col for col in opts if col in raw.columns]
        if len(found)!=1:fail(f'No uniquely identified dosage for {r.VARIANT_ID}; expected {opts}, raw header sample {raw.columns[5:12].tolist()}')
        vid_to_col[r.VARIANT_ID]=found[0]
    ids=sorted(vid_to_col)
    D=raw[[vid_to_col[v] for v in ids]].to_numpy(dtype=float)
    if np.any((D[np.isfinite(D)]<0)|(D[np.isfinite(D)]>2)):
        fail('Invalid dosage values in raw; check PLINK export alleles')
    if np.any(~np.isclose(D[np.isfinite(D)],np.round(D[np.isfinite(D)]),atol=.001)):
        fail('Noninteger dosage values; expected hard-called genotypes')
    id_ix={vid:i for i,vid in enumerate(ids)}
    called=np.isfinite(D); ncalled=called.sum(axis=0); AC=np.nansum(D,axis=0)
    AF=np.divide(AC,2*ncalled,out=np.full(len(ids),np.nan),where=ncalled>0)
    miss=1-ncalled/n
    var_df=pd.DataFrame({'VARIANT_ID':ids,'ALT_AC':AC.astype(int),'ALT_AF':AF,'MISSING_RATE':miss,'N_CALLED':ncalled})
    var_df['PASS_AAF']=var_df.ALT_AF.le(a.max_aaf)&var_df.ALT_AF.gt(0)
    var_df['PASS_SITE_CALL_RATE']=var_df.MISSING_RATE.le(a.max_site_missing)
    var_df['IN_PRIMARY_MASK']=var_df.PASS_AAF&var_df.PASS_SITE_CALL_RATE
    var_df=manifest.merge(var_df,on='VARIANT_ID',how='left',validate='many_to_one')
    var_df.to_csv(out/'03_variant_eligibility.tsv',sep='\t',index=False)
    var_lookup=var_df.drop_duplicates('VARIANT_ID').set_index('VARIANT_ID')
    carrier_sets={}; gene_summaries=[]; region_summaries=[]; variant_region=[]; topvars=[]
    groupings = [('REGION5',REGIONS5),('REGION3',REGIONS3)]
    if a.grouping != 'both':
        groupings = [g for g in groupings if g[0] == 'REGION' + a.grouping]
    rng=np.random.default_rng(a.seed)
    for gene in sorted(manifest.GENE.unique()):
        gene_ids=sorted(set(manifest.loc[manifest.GENE==gene,'VARIANT_ID']))
        chosen=[v for v in gene_ids if bool(var_lookup.loc[v,'IN_PRIMARY_MASK'])]
        all_k=len(gene_ids)
        if not chosen:
            print(f'[WARN] {gene}: 0 variants after AAF/call rate filtering')
            for regcol,grps in groupings:
                for rg in grps:
                    region_summaries.append({'GENE':gene,'GROUPING':regcol,'REGION':rg,'N_CALLED':0,'N_CARRIERS':0,'CARRIER_RATE':np.nan,'N_SELECTED_VARIANTS':0,'N_EXCLUDED_LOW_COVERAGE':np.nan})
            gene_summaries.append({'GENE':gene,'N_ANNOTATED_VARIANTS':all_k,'N_SELECTED_VARIANTS':0,'N_ELIGIBLE_SAMPLES':0,'N_CARRIERS':0})
            continue
        k=np.array([id_ix[v] for v in chosen]); sub=D[:,k]
        # Known carriers are eligible despite low overall call rate; noncarriers need adequate site coverage.
        yes=(sub>=1).any(axis=1); cov=np.isfinite(sub).mean(axis=1)
        good=yes|(cov>=a.min_gene_call_rate)
        if np.any(yes&~good):fail('Internal inconsistency: carrier not eligible')
        C=int((good&yes).sum()); NE=int(good.sum());carrier_sets[gene]=(yes,good)
        gene_summaries.append({'GENE':gene,'N_ANNOTATED_VARIANTS':all_k,'N_SELECTED_VARIANTS':len(chosen),'N_ELIGIBLE_SAMPLES':NE,'N_CARRIERS':C,'CARRIER_RATE':C/NE if NE else np.nan,'TEST_ELIGIBLE_50':C>=a.min_carriers})
        for regcol,grps in groupings:
            region=sample[regcol].to_numpy();sizes=[];carriers=[]
            for rg in grps:
                isr=(region==rg);den=int(np.sum(good&isr));pos=int(np.sum(good&yes&isr))
                sizes.append(den);carriers.append(pos)
                region_summaries.append({'GENE':gene,'GROUPING':regcol,'REGION':rg,'N_CALLED':den,
                                         'N_CARRIERS':pos,'CARRIER_RATE':pos/den if den else np.nan,
                                         'N_SELECTED_VARIANTS':len(chosen),'N_EXCLUDED_LOW_COVERAGE':int(np.sum(~good&isr))})
        # ALT allele counts by region for each site; do not call all region-private singletons enriched.
        for vid in chosen:
            d=D[:,id_ix[vid]]; site_ac=int(np.nansum(d));ncarrier=int((d>=1).sum())
            region_ac={rg:int(np.nansum(d[sample.REGION5.to_numpy()==rg])) for rg in REGIONS5}
            counts={rg:int(np.sum((d>=1)&(sample.REGION5.to_numpy()==rg))) for rg in REGIONS5}
            present_regions=sum(c>0 for c in region_ac.values())
            predominant=max(REGIONS5,key=lambda rg:region_ac[rg]); frac=region_ac[predominant]/site_ac if site_ac else np.nan
            variant_region.append({'GENE':gene,'VARIANT_ID':vid,'ALT_AC':site_ac,'N_CARRIERS':ncarrier,
                                   'N_REGIONS_WITH_ALT':present_regions,'PREDOMINANT_REGION':predominant,
                                   'PREDOMINANT_REGION_ALT_FRACTION':frac,'RECURRENT_AC_GE_3':site_ac>=3,
                                   **{f'AC_{r}':region_ac[r] for r in REGIONS5},
                                   **{f'N_CARRIERS_{r}':counts[r] for r in REGIONS5}})
    gs=pd.DataFrame(gene_summaries);rs=pd.DataFrame(region_summaries)
    gs.to_csv(out/'04_gene_carrier_counts.tsv',sep='\t',index=False)
    rs.to_csv(out/'05_gene_region_carrier_rates.tsv',sep='\t',index=False)
    pd.DataFrame(variant_region).to_csv(out/'06_variant_region_allele_counts.tsv',sep='\t',index=False)
    # Permutation tests for 5/3 groups; prior filter is per-gene overall carrier count >= threshold.
    tests=[]
    for gene in sorted(carrier_sets):
        carrier,eligible=carrier_sets[gene];total=int((carrier&eligible).sum())
        if total<a.min_carriers:
            print(f'[INFO] {gene}: {total} carriers < {a.min_carriers}, no confirmatory region tests')
            continue
        for region_col,grps in groupings:
            region=sample[region_col].to_numpy()
            N=np.array([np.sum(eligible&(region==rg)) for rg in grps],dtype=int)
            C=np.array([np.sum(eligible&carrier&(region==rg)) for rg in grps],dtype=int)
            valid=N>0
            if valid.sum()<2:continue
            chi,p=monte_carlo_p(N[valid],C[valid],a.permutations,rng)
            x={'GENE':gene,'GROUPING':region_col,'N_CARRIERS':total,'N_ELIGIBLE':int(eligible.sum()),
               'N_REGIONS':int(valid.sum()),'CHI2':chi,'PERM_P':p,'N_PERM':a.permutations}
            if a.adjust_cols:
                cols=[c.strip() for c in a.adjust_cols.split(',') if c.strip()]
                missing=[c for c in cols if c not in sample]
                if missing:fail(f'Requested covariates absent from metadata: {missing}')
                ap,reason=adjusted_region_p(sample,carrier,eligible,cols,region_col)
                x.update({'ADJUSTED_GLM_LRT_P':ap,'ADJUSTED_STATUS':reason})
            tests.append(x)
    td=pd.DataFrame(tests)
    if len(td):
        td['FDR_BH']=np.nan
        for group, _ in groupings:
            pick=td.GROUPING==group
            td.loc[pick,'FDR_BH']=p_bh(td.loc[pick,'PERM_P'].to_numpy())
        if 'ADJUSTED_GLM_LRT_P' in td:
            td['ADJUSTED_FDR_BH']=np.nan
            for group, _ in groupings:
                pick=td.GROUPING==group
                td.loc[pick,'ADJUSTED_FDR_BH']=p_bh(pd.to_numeric(td.loc[pick,'ADJUSTED_GLM_LRT_P'],errors='coerce').to_numpy())
    td.to_csv(out/'07_regional_tests.tsv',sep='\t',index=False)
    # Aggregate recurrent regional composition per gene (AC>=3), sensitivity to singleton-heavy profiles.
    vr=pd.DataFrame(variant_region)
    allele_comp=[]
    if len(vr):
        for gene,d in vr.groupby('GENE'):
            rec=d.loc[d.ALT_AC>=3]
            allele_comp.append({'GENE':gene,'N_TOTAL_SITES':len(d),'N_REC_AC_GE3':len(rec),
                                'N_REC_SITES_IN_ONE_REGION':int((rec.N_REGIONS_WITH_ALT==1).sum()),
                                'N_REC_SITES_GE80PCT_ONE_REGION':int((rec.PREDOMINANT_REGION_ALT_FRACTION>=0.8).sum()),
                                'N_SINGLETON_SITES':int((d.ALT_AC==1).sum()),
                                'N_AC2_SITES':int((d.ALT_AC==2).sum())})
    pd.DataFrame(allele_comp).to_csv(out/'08_allelic_composition_summary.tsv',sep='\t',index=False)
    # Optional figure (public-level aggregates only).
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        sub=rs[(rs.GROUPING=='REGION5') & rs.GENE.isin(gs.loc[gs.N_CARRIERS>=a.min_carriers,'GENE'])].copy()
        if len(sub):
            mat=sub.pivot(index='GENE',columns='REGION',values='CARRIER_RATE').reindex(columns=REGIONS5)
            plt.figure(figsize=(8, max(3,0.43*len(mat)+1)))
            im=plt.imshow(100*mat.to_numpy(),aspect='auto')
            plt.xticks(range(len(REGIONS5)),REGIONS5,rotation=30,ha='right')
            plt.yticks(range(len(mat)),list(mat.index))
            plt.colorbar(im,label='Carrier rate (%)')
            for yi in range(len(mat)):
                for xi in range(len(REGIONS5)):
                    v=mat.iat[yi,xi]
                    if np.isfinite(v):plt.text(xi,yi,f'{v*100:.2f}',ha='center',va='center',fontsize=7)
            plt.title('CHARLS rare functional variant carrier rates by region')
            plt.tight_layout();plt.savefig(out/'09_gene_region_carrier_heatmap.png',dpi=230);plt.close()
    except ImportError:
        print('[WARN] matplotlib missing; skipping heatmap')
    report={'N_GENOTYPED_MATCHED':n,'REGIONS5':sample.REGION5.value_counts().to_dict(),
            'N_GENES':len(gs),'N_GENES_WITH_50_CARRIERS':int((gs.N_CARRIERS>=a.min_carriers).sum()),
            'FUNCTIONAL_MASK':'from REGENIE mask manifest','AAF_MAX':a.max_aaf,
            'SITE_MAX_MISSING':a.max_site_missing,'GENE_MIN_CALL_RATE':a.min_gene_call_rate,
            'N_PERM':a.permutations,'NOTE':'All p values exploratory unless masks/regions fixed a priori. No variant-level causality claim.'}
    (out/'run_summary.json').write_text(json.dumps(report,indent=2,ensure_ascii=False))
    print('[DONE] Outputs:',out)
    print('Region sample counts:',report['REGIONS5'])
    print('Genes reaching carrier threshold:',report['N_GENES_WITH_50_CARRIERS'])
    if len(td):print(td.sort_values(['GROUPING','FDR_BH']).to_string(index=False))

def main():
    p=argparse.ArgumentParser(description='CHARLS gene rare functional carrier geography (two-stage)')
    sub=p.add_subparsers(dest='action',required=True)
    a=sub.add_parser('inspect',help='Inspect metadata and verify coverage of the supplied five-region mapping')
    a.add_argument('--metadata',required=True)
    a.add_argument('--province-col')
    a.add_argument('--ethnicity-col')
    a.add_argument('--region-col')
    a.add_argument('--region-map',default=DEFAULT_REGION_MAP,help='Input mapping TSV (defaults to file beside script)')
    a.add_argument('--template-output',default=None,help='Optional: write ONLY unmapped province values for review')
    b=sub.add_parser('prepare',help='Build functional site manifest and PLINK2 export of ALT allele dosage')
    b.add_argument('--work',default=DEFAULT_WORK);b.add_argument('--outdir')
    b.add_argument('--pfile');b.add_argument('--annotation');b.add_argument('--setlist');b.add_argument('--masks');b.add_argument('--sig')
    b.add_argument('--mask-name',default='Protein_altering_splice');b.add_argument('--plink2',default='plink2')
    b.add_argument('--threads',type=int,default=8);b.add_argument('--memory',type=int,default=16000);b.add_argument('--keep')
    b.add_argument('--skip-export',action='store_true')
    c=sub.add_parser('analyze',help='Join birthplace metadata, filter sites by ALT AF, compare 5/3 geographic groups')
    c.add_argument('--work',default=DEFAULT_WORK);c.add_argument('--outdir');c.add_argument('--raw')
    c.add_argument('--metadata',required=True);c.add_argument('--iid-col',default='IID')
    c.add_argument('--province-col');c.add_argument('--region-map',default=DEFAULT_REGION_MAP);c.add_argument('--region-col')
    c.add_argument('--ethnicity-col');c.add_argument('--han-values',default='Han,汉族')
    c.add_argument('--max-aaf',type=float,default=0.01);c.add_argument('--max-site-missing',type=float,default=0.02)
    c.add_argument('--min-gene-call-rate',type=float,default=0.95)
    c.add_argument('--min-carriers',type=int,default=50)
    c.add_argument('--permutations',type=int,default=10000);c.add_argument('--seed',type=int,default=20261015)
    c.add_argument('--grouping',choices=['both','5','3'],default='both',help='Run 5 regions, 3 regions, or both (default: both)')
    c.add_argument('--covar',help='Optional separate CSV/TSV covariate file; matched by IID')
    c.add_argument('--covar-iid-col',default='IID',help='Sample ID column name in the separate covariate file')
    c.add_argument('--adjust-cols',default='',help='Covariates from --covar file if provided, otherwise from --metadata. Requires statsmodels/scipy')
    args=p.parse_args()
    if args.action=='inspect':inspect(args)
    elif args.action=='prepare':prepare(args)
    else:analyze(args)

if __name__=='__main__':main()
