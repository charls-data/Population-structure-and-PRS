#!/usr/bin/env python3
# Figure 5c | Plot regional carrier heatmap

"""CHARLS regional rare-functional carrier heatmap for a manuscript figure.

Inputs are outputs of 01_estimate_regional_carrier_rates_and_permute.py analyze:
  05_gene_region_carrier_rates.tsv
  07_regional_tests.tsv
  04_gene_carrier_counts.tsv

The figure is a descriptive visualization. Cell color is log2(region-specific
carrier rate / pooled rate for the same gene), while cell text is the raw
carrier percentage. FDR comes directly from regional permutation results.

Examples:
  python fig05c_plot_regional_carrier_heatmap.py \
      --input-dir ./rare_geo_carriers --out-prefix Fig5_regional
  python fig05c_plot_regional_carrier_heatmap.py \
      --input-dir ./rare_geo_carriers --scope all --out-prefix SFig_regional_all
  python fig05c_plot_regional_carrier_heatmap.py \
      --input-dir ./rare_geo_carriers --grouping REGION3 --out-prefix SFig_regional_3

Requires: pandas, numpy, matplotlib. Does not load any individual genotypes.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib import cm
from matplotlib.colorbar import ColorbarBase
from matplotlib.patches import Rectangle

REGION_ORDER = {
    'REGION5': ['North', 'East', 'Central', 'Southwest', 'Lingnan'],
    'REGION3': ['North', 'South', 'Lingnan'],
}
MAIN_PRIORITY = ['HBB', 'LDLR', 'SLC22A12', 'TMPRSS11F']

def load_results(folder: Path):
    names = ['05_gene_region_carrier_rates.tsv', '07_regional_tests.tsv', '04_gene_carrier_counts.tsv']
    for name in names:
        if not (folder / name).is_file():
            raise FileNotFoundError(f'Missing input: {folder/name}')
    rates = pd.read_csv(folder/names[0], sep='\t')
    tests = pd.read_csv(folder/names[1], sep='\t')
    counts = pd.read_csv(folder/names[2], sep='\t')
    for title, data, expected in [
        ('rates', rates, ['GENE','GROUPING','REGION','N_CALLED','N_CARRIERS','CARRIER_RATE']),
        ('tests', tests, ['GENE','GROUPING','PERM_P','FDR_BH']),
        ('gene counts', counts, ['GENE','N_CARRIERS'])
    ]:
        missing = sorted(set(expected)-set(data.columns))
        if missing: raise ValueError(f'{title} missing columns {missing}')
    if rates.duplicated(['GENE','GROUPING','REGION']).any():
        raise ValueError('Repeated gene/group/region combinations in rates table.')
    if tests.duplicated(['GENE','GROUPING']).any():
        raise ValueError('Repeated gene/group combinations in tests table.')
    return rates, tests, counts

def selected_data(rates, tests, counts, grouping, scope, fdr, min_carriers, q_col):
    order = REGION_ORDER[grouping]
    rt = rates[rates['GROUPING']==grouping].copy()
    tt = tests[tests['GROUPING']==grouping].copy()
    if rt.empty or tt.empty:
        raise ValueError(f'No data for {grouping}; available rates groups {rates.GROUPING.unique()}')
    if q_col not in tt.columns:
        raise ValueError(f'Selected q-value column {q_col!r} missing from regional tests.')
    tt['PLOT_Q'] = pd.to_numeric(tt[q_col], errors='coerce')
    rt[['N_CALLED','N_CARRIERS']] = rt[['N_CALLED','N_CARRIERS']].apply(pd.to_numeric,errors='raise')
    if not np.all(rt['N_CARRIERS'].ge(0) & rt['N_CALLED'].ge(rt['N_CARRIERS']) & rt['N_CALLED'].gt(0)):
        raise ValueError('Invalid carrier or denominator counts')
    rt['CARRIER_RATE_RECOMPUTED'] = rt.N_CARRIERS/rt.N_CALLED
    if not np.allclose(rt['CARRIER_RATE_RECOMPUTED'], pd.to_numeric(rt['CARRIER_RATE']), rtol=0, atol=1e-8):
        raise ValueError('CARRIER_RATE column does not equal N_CARRIERS/N_CALLED')
    cc = counts.set_index('GENE')
    eligible = set(cc[cc['N_CARRIERS'] >= min_carriers].index)
    eligible &= set(tt.GENE)
    if scope == 'significant':
        included = set(tt[(tt.GENE.isin(eligible)) & (tt.PLOT_Q < fdr)].GENE)
    else:
        included = eligible
    if not included:
        raise ValueError(f'No genes meet scope={scope}, min_carriers={min_carriers}, FDR<{fdr}')
    if scope == 'significant':
        genes = [g for g in MAIN_PRIORITY if g in included]
        genes += sorted(included - set(genes), key=lambda g:(float(tt.loc[tt.GENE.eq(g),'PLOT_Q'].iloc[0]),g))
    else:
        genes = sorted(included, key=lambda g:(float(tt.loc[tt.GENE.eq(g),'PLOT_Q'].iloc[0]),g))
    rows = []
    for gene in genes:
        sub = rt[rt.GENE.eq(gene)].set_index('REGION')
        missing = set(order)-set(sub.index)
        if missing: raise ValueError(f'{gene}: missing region(s) {sorted(missing)}')
        sub = sub.loc[order]
        pooled_carriers = int(sub.N_CARRIERS.sum())
        pooled_n = int(sub.N_CALLED.sum())
        if gene in cc.index and pooled_carriers != int(cc.loc[gene,'N_CARRIERS']):
            raise ValueError(f'{gene}: regional carrier sum {pooled_carriers} != 04_gene_carrier_counts {cc.loc[gene,"N_CARRIERS"]}')
        gene_rate = pooled_carriers/pooled_n
        q = float(tt.loc[tt.GENE.eq(gene),'PLOT_Q'].iloc[0])
        for region, rec in sub.iterrows():
            r = float(rec.CARRIER_RATE_RECOMPUTED)
            # Suppress divide-by-zero: a true zero has no finite fold change.
            fold = r/gene_rate if gene_rate > 0 else np.nan
            log2fc = np.log2(fold) if fold > 0 else float('-inf')
            rows.append(dict(GENE=gene, REGION=region, GROUPING=grouping,
                             N_CARRIERS=int(rec.N_CARRIERS),N_CALLED=int(rec.N_CALLED),
                             CARRIER_RATE=r, COHORT_GENE_CARRIER_RATE=gene_rate,
                             FOLD_RELATIVE_TO_COHORT=fold, LOG2_FOLD=log2fc,
                             GENE_TOTAL_CARRIERS=pooled_carriers, DISPLAYED_Q=q, Q_SOURCE=q_col))
    df = pd.DataFrame(rows)
    # Verify regional sample size consistency across all genes (plot labels rely on it)
    sample_denominators = {}
    for region in order:
        ns = df.loc[df.REGION.eq(region),'N_CALLED'].unique()
        if len(ns) == 1: sample_denominators[region] = int(ns[0])
        else: sample_denominators[region] = None  # Gene-specific missingness; don't lie in column headers
    return df, genes, order, sample_denominators

def contrast_color(rgba):
    rgb = np.array(rgba[:3]); linear = np.where(rgb<=0.04045,rgb/12.92,((rgb+0.055)/1.055)**2.4)
    lum = float(linear @ np.array([0.2126,0.7152,0.0722]))
    return '#ffffff' if lum<0.26 else '#18232d'

def p_label(q):
    if np.isnan(q): return 'NA'
    if q < 0.001: return '<0.001'
    if q < 0.01: return f'{q:.3f}'
    return f'{q:.2f}'

def draw(df, genes, regions, denoms, out_prefix: Path, scope: str, panel_label: str, vmax: float):
    n_genes=len(genes); n_regions=len(regions)
    width = 7.6 if n_regions==5 else 6.9
    height = (3.20 if n_genes<=5 else max(4.8, 1.4 + 0.33*n_genes))
    if n_genes <=5:
        top=0.79; bottom=0.27
    else:
        top=0.89; bottom=0.19
    plt.rcParams.update({
        'font.family':'DejaVu Sans', 'font.size':8.4,
        'pdf.fonttype':42, 'ps.fonttype':42, 'svg.fonttype':'none',
        'axes.unicode_minus':False,
    })
    fig=plt.figure(figsize=(width,height),facecolor='white')
    ax=fig.add_axes([0.20,bottom,0.57,top-bottom])
    norm=TwoSlopeNorm(vcenter=0,vmin=-vmax,vmax=vmax)
    cmap=plt.get_cmap('RdBu_r').copy()
    for i,gene in enumerate(genes):
        sub=df[df.GENE.eq(gene)].set_index('REGION').loc[regions]
        for j,region in enumerate(regions):
            row=sub.loc[region]
            val=float(row.LOG2_FOLD)
            clip_val = -vmax if np.isneginf(val) else np.clip(val,-vmax,vmax)
            rgba=cmap(norm(clip_val))
            ax.add_patch(Rectangle((j-0.47,i-0.43),0.94,0.86,facecolor=rgba,edgecolor='white',linewidth=2.0))
            label=f'{100*float(row.CARRIER_RATE):.2f}%'
            ax.text(j,i,label,ha='center',va='center',fontsize=(8.8 if n_genes<=5 else 7.1),
                    fontweight='medium',color=contrast_color(rgba))
        first=sub.iloc[0]
        ax.text(-0.65,i-0.13,rf'$\it{{{gene}}}$',va='center',ha='right',fontsize=9.2,
                color='#152737',clip_on=False)
        ax.text(-0.65,i+0.21,f'n={int(first.GENE_TOTAL_CARRIERS):,}',va='center',ha='right',
                fontsize=7.0,color='#667786',clip_on=False)
        q=float(first.DISPLAYED_Q)
        ax.text(n_regions+0.16,i,p_label(q),va='center',ha='center',fontsize=8.2,
                fontweight=('bold' if q<0.05 else 'normal'), color=('#1f3947' if q<0.05 else '#768591'),clip_on=False)
    ax.set_xlim(-0.5,n_regions-0.5); ax.set_ylim(n_genes-0.5,-0.5)
    ax.set_xticks(range(n_regions)); ax.set_yticks([])
    labels=[]
    for region in regions:
        n=denoms[region]
        labels.append(f'{region}\n(n={n:,})' if n is not None else region)
    ax.set_xticklabels(labels,fontsize=(7.9 if n_regions==5 else 8.3),linespacing=1.45)
    ax.tick_params(axis='x',length=0,pad=6)
    ax.xaxis.set_ticks_position('top');ax.xaxis.set_label_position('top')
    for spine in ax.spines.values():spine.set_visible(False)
    ax.text(n_regions+0.16,-0.75,'FDR q',ha='center',va='bottom',fontsize=7.9,color='#495a65',clip_on=False)
    if panel_label:
        fig.text(0.025,0.965,panel_label,fontweight='bold',fontsize=13,ha='left',va='top')
    if scope == 'significant':
        fig.text(0.20,0.987,'Genes with regional heterogeneity (FDR < 0.05)',fontsize=8.4,
                 ha='left',va='top',color='#3a4b56')
    else:
        fig.text(0.20,0.987,'Rare functional carrier rates by region',fontsize=8.4,
                 ha='left',va='top',color='#3a4b56')
    # Horizontal color legend: color represents relative deviation WITHIN each gene.
    cax=fig.add_axes([0.27,0.093 if n_genes<=5 else 0.073,0.39,0.030 if n_genes<=5 else 0.018])
    cb=ColorbarBase(cax,cmap=cmap,norm=norm,orientation='horizontal',ticks=[-vmax,-1,0,1,vmax])
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2,labelsize=7,pad=3)
    cb.ax.set_xticklabels([f'{2**(-vmax):g}×','0.5×','1×','2×',f'{2**vmax:g}×'])
    fig.text(0.465,0.153 if n_genes<=5 else 0.121,
             'Relative carrier rate (region / pooled rate)',ha='center',fontsize=7.4,color='#56616a')
    out_prefix.parent.mkdir(parents=True,exist_ok=True)
    for ext in ['pdf','svg','png']:
        dst=str(out_prefix)+'.'+ext
        fig.savefig(dst,dpi=450,facecolor='white',bbox_inches=None,metadata=({'Creator':'CHARLS rare variant regional carrier plot'} if ext=='pdf' else None))
        print('[WROTE]',dst)
    plt.close(fig)

def main():
    ap=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--input-dir',type=Path,required=True,help='Folder with 04/05/07 summary TSV files; no .raw needed.')
    ap.add_argument('--out-prefix',type=Path,default=Path('Fig5_regional_carrier_heatmap'))
    ap.add_argument('--scope',choices=['significant','all'],default='significant',help='Main-panel FDR-significant genes vs supplementary all eligible genes.')
    ap.add_argument('--grouping',choices=['REGION5','REGION3'],default='REGION5')
    ap.add_argument('--fdr-cutoff',type=float,default=0.05)
    ap.add_argument('--q-col',choices=['FDR_BH','ADJUSTED_FDR_BH'],default='FDR_BH',
                    help='Existing q-value column for selection/labels; defaults to unadjusted permutation FDR.')
    ap.add_argument('--min-carriers',type=int,default=50)
    ap.add_argument('--panel-label',default='',help='Optional Figure panel letter such as c.')
    ap.add_argument('--color-range',type=float,default=2,help='Symmetric log2 fold range (default +/-2, 0.25x to 4x).')
    a=ap.parse_args()
    if a.color_range <=1: raise ValueError('--color-range must exceed 1')
    rates,tests,counts=load_results(a.input_dir)
    data,genes,regions,denoms=selected_data(rates,tests,counts,a.grouping,a.scope,a.fdr_cutoff,a.min_carriers,a.q_col)
    print(f'[INFO] {a.grouping}; scope={a.scope}; genes={genes}; regions={regions}')
    print(f'[INFO] Total regional samples: {data[data.GENE.eq(genes[0])].N_CALLED.sum():,}')
    draw(data,genes,regions,denoms,a.out_prefix,a.scope,a.panel_label,a.color_range)
    out_table=Path(str(a.out_prefix)+'_plot_data.tsv')
    data.to_csv(out_table,sep='\t',index=False,float_format='%.8g')
    print('[WROTE]',out_table)

if __name__=='__main__':
    main()
