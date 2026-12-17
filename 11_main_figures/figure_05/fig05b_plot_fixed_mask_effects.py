#!/usr/bin/env python3
# Figure 5b | Plot fixed mask effects

"""CHARLS Fig 5 | classic gene-level rare-variant burden forest plots.

Published visual precedent (NOT a claim of identical burden definitions):
    Wang X et al. J Hum Genet 68, 565–570 (2023), Figure 2.
    https://doi.org/10.1038/s10038-023-01147-z

Figure: association-specific REGENIE ADD burden coefficients:
  binary OR = exp(BETA), log-scaled, Wald 95% CI;
  quantitative beta (either original model units, or divided by observed SD), Wald 95% CI.
No variant-level beta is inferred. No effect is refit or imputed.

Publication safety:
  * Excludes *trait* bl_hgb (including rare_QT2_bl_hgb), NOT gene HBB.
  * By default restricts to final omnibus-significant gene/phenotype pairs from two
    05_gene_best_corrected.tsv files, BUT obtains plotted effects from fixed ADD
    Protein_altering_splice 0.01 rows in --top-hits.
  * A pair significant in omnibus analysis is NOT automatically significant in ADD.
    Per-ADD P and 95% CIs remain test-specific and nominal.
  * Adds audits for input exclusions and missing final pairs.
  * Does not mislabel the total phenotype sample N as number of variant carriers.
"""
from __future__ import annotations
import argparse
import math
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator, NullLocator
from fig05_plot_helpers import (table, require, numeric, load_policy, with_labels, load_label_map,
                         savefig, style, NAVY, TEAL, BLUE, INK, GREY, gene_label)

NO_EFFECT = '#74828C'
GRID = '#E8EDF0'

def normalize_code(code):
    x = str(code).strip()
    for pre in ('rare_QT2_', 'rare_QT_', 'rare_BT_'):
        if x.startswith(pre):
            return x[len(pre):]
    return x

def bools(series, name):
    x=series.astype(str).str.strip().str.lower()
    allowed={'true':True,'1':True,'t':True,'yes':True,'false':False,'0':False,'f':False,'no':False}
    bad=~x.isin(allowed)
    if bad.any():
        raise ValueError(f'{name} contains unexpected values: {x[bad].value_counts().head().to_dict()}')
    return x.map(allowed).astype(bool)

def final_pairs_from_05(bt05, qt05):
    results=[]
    for mode,path in [('BT',bt05),('QT',qt05)]:
        if not Path(path).is_file():
            raise FileNotFoundError(f'{mode} final association table is missing: {path}')
        d=table(path)
        require(d,['GENE','PHENO','PASS_HIERARCHICAL_BONF'],path)
        sig=bools(d.PASS_HIERARCHICAL_BONF,'PASS_HIERARCHICAL_BONF')
        sub=d.loc[sig,['GENE','PHENO']].copy()
        sub['PHENO_CODE']=sub.PHENO.map(normalize_code)
        sub['MODE']=mode
        results.append(sub[['MODE','PHENO_CODE','GENE']])
    out=pd.concat(results,ignore_index=True).drop_duplicates()
    out=out[out.PHENO_CODE.str.lower()!='bl_hgb'].copy()
    if out.empty:
        raise ValueError('No significant pairs in final 05 results after excluding bl_hgb.')
    return out

def phenotype_sd(path, traits):
    if not path:
        raise ValueError('--qt-pheno is required when --qt-scale observed-sd')
    d=table(path)
    sd={}
    for trait in sorted(traits):
        if trait not in d.columns:
            raise ValueError(f'QT column {trait!r} missing from {path}; columns={d.columns.tolist()[:12]}')
        v=numeric(d[trait]).replace(-9,np.nan)
        value=float(v.std(ddof=1))
        if not np.isfinite(value) or value<=0:
            raise ValueError(f'QT column {trait} has invalid observed SD: {value}')
        sd[trait]=value
    return sd

def gene_trait_label(gene,phenotype):
    # Use native font italic for HGNC gene name; avoid TeX parsing special genes.
    return f'{gene}  ·  {phenotype}'

def fmt_effect(x,lo,hi,mode):
    if mode=='BT':
        return f'{x:.2f} [{lo:.2f}, {hi:.2f}]'
    return f'{x:+.2f} [{lo:+.2f}, {hi:+.2f}]'

def calculate_plot_rows(args):
    out=Path(args.out_dir);out.mkdir(parents=True,exist_ok=True)
    raw=table(args.top_hits)
    require(raw,['MODE','PHENO_CODE','GENE','TEST','MASK','AAF_BIN','BETA','SE','LOG10P','PASS_BONF'],args.top_hits)
    dat=with_labels(raw,load_policy(args.policy_file,args.policy))
    dat['PHENO_CODE']=dat.PHENO_CODE.map(normalize_code)
    dat['DROP_HGB']=dat.PHENO_CODE.str.lower().eq('bl_hgb')
    dat['DROP_POLICY']=~dat.POLICY_KEEP
    dat['TEST_MATCH']=dat.TEST.astype(str).eq(args.test)
    dat['MASK_MATCH']=dat.MASK.astype(str).eq(args.mask)
    dat['AAF_MATCH']=np.isclose(numeric(dat.AAF_BIN),args.aaf,atol=1e-10,rtol=1e-8)
    dat['REASON']=np.select([dat.DROP_HGB,dat.DROP_POLICY,~dat.TEST_MATCH,~dat.MASK_MATCH,~dat.AAF_MATCH],
       ['EXCLUDED_TRAIT_bl_hgb','POLICY','TEST','MASK','AAF_BIN'],default='ELIGIBLE')
    dat[['MODE','CODE_ORIGINAL','PHENO_CODE','GENE','REASON','BETA','SE','LOG10P','PASS_BONF']].to_csv(
        out/'Fig5b_all_input_audit.tsv',sep='\t',index=False)
    print(f'[INFO] Excluded {int(dat.DROP_HGB.sum())} bl_hgb input rows; gene HBB retained.')
    d=dat.loc[dat.REASON=='ELIGIBLE'].copy()
    for c in ['BETA','SE','LOG10P']:
        d[c]=numeric(d[c])
    d=d[np.isfinite(d.BETA)&np.isfinite(d.SE)&(d.SE>0)].copy()
    d['PASS_ADD_BONF']=bools(d.PASS_BONF,'PASS_BONF')
    # Strictly disallow conflicting rows for same gene-phenotype, which could mix different model fits.
    d=d.sort_values('LOG10P',ascending=False)
    dup=d.duplicated(['MODE','PHENO_CODE','GENE'],keep=False)
    if dup.any():
        check=d.loc[dup,['MODE','PHENO_CODE','GENE','BETA','SE']]
        if check.groupby(['MODE','PHENO_CODE','GENE'])[['BETA','SE']].nunique().gt(1).any().any():
            raise ValueError('Multiple conflicting ADD results for the same gene/trait: '+check.head(8).to_string(index=False))
        d=d.drop_duplicates(['MODE','PHENO_CODE','GENE'])
    if args.final_pairs_mode=='require':
        root=Path(args.root).expanduser()
        bt05=args.bt05 or root/'regenie_step2_BT_stats_v2_strict_clean'/'05_gene_best_corrected.tsv'
        qt05=args.qt05 or root/'regenie_step2_QT_stats_v2_strict_clean'/'05_gene_best_corrected.tsv'
        pairs=final_pairs_from_05(bt05,qt05)
        pairs.to_csv(out/'Fig5b_final_gene_trait_pairs.tsv',sep='\t',index=False)
        actual=d[['MODE','PHENO_CODE','GENE']].drop_duplicates()
        missing=pairs.merge(actual,how='left',on=['MODE','PHENO_CODE','GENE'],indicator=True)
        missing=missing[missing._merge=='left_only'].drop(columns=['_merge'])
        missing.to_csv(out/'Fig5b_final_pairs_without_fixed_ADD.tsv',sep='\t',index=False)
        if not missing.empty:
            print(f'[NOTE] {len(missing)} final-significant gene/trait pairs have no matching fixed ADD rows in --top-hits; see audit.',file=sys.stderr)
        d=d.merge(pairs,on=['MODE','PHENO_CODE','GENE'],how='inner',validate='one_to_one')
        if d.empty:raise ValueError('No ADD results overlap the final 05 significant gene-trait pairs. Check input versions.')
        d['FINAL_OMNIBUS_SIGNIFICANT']=True
    else:
        print('[WARN] Final 05-pair restriction disabled. Use only for PREVIEW or audits, not publication.',file=sys.stderr)
        d['FINAL_OMNIBUS_SIGNIFICANT']=pd.NA
    if args.only_add_significant:
        d=d[d.PASS_ADD_BONF].copy()
    if args.pairs:
        pairs=table(args.pairs)
        require(pairs,['MODE','PHENO_CODE','GENE'],args.pairs)
        pairs['PHENO_CODE']=pairs.PHENO_CODE.map(normalize_code)
        pairs=pairs[['MODE','PHENO_CODE','GENE']].drop_duplicates()
        d=d.merge(pairs,on=['MODE','PHENO_CODE','GENE'],how='inner',validate='one_to_one')
    if d.empty:raise ValueError('No associations left after the final filters.')
    d=d.sort_values(['MODE','LOG10P','GENE'],ascending=[True,False,True])
    # Keep explicit cap to prevent visual overload; output the full table anyway.
    sampled=d.copy()
    if args.max_per_mode>0:
        sampled=(d.groupby('MODE',sort=False,group_keys=False).head(args.max_per_mode).copy())
    sd=phenotype_sd(args.qt_pheno,set(sampled.loc[sampled.MODE=='QT','PHENO_CODE'])) if args.qt_scale=='observed-sd' and (sampled.MODE=='QT').any() else {}
    rows=[]
    for _,r in sampled.iterrows():
        mode=r.MODE; beta=float(r.BETA); se=float(r.SE)
        if mode=='BT':
            if abs(beta)+1.96*se > 60:
                raise ValueError(f'Extreme OR, check beta,SE: {r.GENE}/{r.PHENO_CODE} ({beta},{se})')
            est,low,high=np.exp([beta,beta-1.96*se,beta+1.96*se]); scale='OR'; denom=np.nan
        else:
            denom=sd.get(r.PHENO_CODE,1.0)
            est,low,high=(np.array([beta,beta-1.96*se,beta+1.96*se])/denom)
            scale='Beta / observed phenotype SD' if args.qt_scale=='observed-sd' else 'Beta (model units)'
        rows.append(dict(MODE=mode,PHENO_CODE=r.PHENO_CODE,GENE=r.GENE,
                PHENO_LABEL=r.PHENO_DISPLAY,GENE_LABEL=gene_label(r.GENE),
                BETA=beta,SE=se,LOG10P=float(r.LOG10P),P_ADD=10.0**(-min(float(r.LOG10P),320)),
                EST=est,LO=low,HI=high,SCALE=scale,DENOM_SD=denom,
                PASS_ADD_BONF=bool(r.PASS_ADD_BONF),
                FINAL_OMNIBUS_SIGNIFICANT=r.FINAL_OMNIBUS_SIGNIFICANT,
                N_TESTED=(r['N'] if 'N' in r else np.nan)))
    plot_df=pd.DataFrame(rows)
    if plot_df.empty:raise ValueError('No effect data to plot')
    assert not plot_df.PHENO_CODE.str.lower().eq('bl_hgb').any()
    plot_df.to_csv(out/'Fig5b_plot_data.tsv',sep='\t',index=False,float_format='%.8g')
    if args.max_per_mode>0:
        unplotted=d.loc[~d.index.isin(sampled.index)].copy()
        unplotted.to_csv(out/'Fig5b_rows_omitted_by_cap.tsv',sep='\t',index=False)
        if len(unplotted):print(f'[WARN] {len(unplotted)} eligible rows truncated by --max-per-mode; see audit.',file=sys.stderr)
    return plot_df

def draw_one(ax,mode,rows,qt_scale,numeric_column=False):
    color=TEAL if mode=='BT' else BLUE
    rows=rows.reset_index(drop=True)
    yy=np.arange(len(rows))
    for i,r in rows.iterrows():
        if not all(np.isfinite([r.EST,r.LO,r.HI])): raise ValueError('Nonfinite estimate')
        ax.plot([r.LO,r.HI],[i,i],color=color,lw=1.65,zorder=3,solid_capstyle='round')
        ax.plot([r.LO,r.LO],[i-.10,i+.10],color=color,lw=1.0,zorder=3)
        ax.plot([r.HI,r.HI],[i-.10,i+.10],color=color,lw=1.0,zorder=3)
        ax.scatter([r.EST],[i],s=37,color=color,edgecolor='white',linewidth=0.7,zorder=4)
    ax.set_yticks(yy,[gene_trait_label(r.GENE_LABEL,r.PHENO_LABEL) for _,r in rows.iterrows()],fontsize=7.8)
    ax.tick_params(axis='y',length=0,pad=7)
    ax.set_ylim(len(rows)-.6,-.6)
    ax.set_axisbelow(True)
    ax.grid(axis='x',color=GRID,lw=.65)
    for s in ('top','right','left'): ax.spines[s].set_visible(False)
    ax.spines['bottom'].set_color('#BBC5CB')
    ax.tick_params(axis='x',labelsize=7.7,length=3,color=GREY,labelcolor=GREY)
    lo=float(min(np.min(rows.LO),1.0 if mode=='BT' else 0.0));hi=float(max(np.max(rows.HI),1.0 if mode=='BT' else 0.0))
    if mode=='BT':
        xlo=max(lo/1.20,1e-8); xhi=hi*1.20
        ax.set_xscale('log');ax.set_xlim(xlo,xhi)
        vals=[0.125,0.25,0.5,1,2,4,8,16,32,64,128,256]
        ticks=[t for t in vals if xlo<=t<=xhi]
        if len(ticks)<2: ticks=[1.,2.] if xlo<=1<=xhi else [xlo,xhi]
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.axvline(1,color=NO_EFFECT,lw=.9,ls=(0,(3,3)),zorder=1)
        ax.set_xlabel('Odds ratio (95% CI; log scale)',fontsize=8.2,labelpad=7)
        ax.set_title('Binary phenotypes',loc='left',fontsize=9.3,fontweight='bold',pad=10,color=NAVY)
    else:
        span=max(hi-lo,1e-3)
        ax.set_xlim(lo-.10*span,hi+.10*span)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.axvline(0,color=NO_EFFECT,lw=.9,ls=(0,(3,3)),zorder=1)
        lab='Burden β (95% CI, phenotype SD units)' if qt_scale=='observed-sd' else 'Burden β (95% CI, model units)'
        ax.set_xlabel(lab,fontsize=8.2,labelpad=7)
        ax.set_title('Quantitative phenotypes',loc='left',fontsize=9.3,fontweight='bold',pad=10,color=NAVY)
    if numeric_column:
        ax.text(1.03,1.055,'Estimate [95% CI]',transform=ax.transAxes,ha='left',va='bottom',fontsize=7.1,color=INK,fontweight='bold',clip_on=False)
        for i,r in rows.iterrows():
            ax.text(1.03,i,fmt_effect(r.EST,r.LO,r.HI,mode),transform=ax.get_yaxis_transform(),
                    ha='left',va='center',fontsize=6.9,color=INK,clip_on=False)
    return ax

def make_figure(df,args):
    modes=[m for m in ('BT','QT') if (df.MODE==m).any()]
    nbt=sum(df.MODE=='BT');nqt=sum(df.MODE=='QT')
    if args.layout=='reference':
        # Similar to Wang et al. J Hum Genet 2023 Figure 2: binary forest above quantitative forest.
        # Add side effect-estimate column, as is conventional in published forest plots.
        fig=plt.figure(figsize=(9.6,max(5.8,2.5+.42*(nbt+nqt))))
        import matplotlib.gridspec as gridspec
        gs=gridspec.GridSpec(len(modes),1,figure=fig,height_ratios=[len(df[df.MODE==m])+1.2 for m in modes],
                            left=.30,right=.70,top=.90,bottom=.11,hspace=.38)
        axes=[fig.add_subplot(gs[i,0]) for i in range(len(modes))]
        for ax,mode in zip(axes,modes):
            draw_one(ax,mode,df[df.MODE==mode],args.qt_scale,numeric_column=True)
        fig.text(.02,.972,args.panel_label,fontsize=13.5,color=NAVY,fontweight='bold',va='top')
        fig.text(.068,.968,'Rare-variant burden associations',fontsize=11.0,color=NAVY,fontweight='bold',va='top')
        fig.text(.50,.027,'Gene-based ADD burden estimates; error bars denote 95% Wald confidence intervals.',
                 fontsize=7,color=GREY,ha='center',va='bottom')
    else:
        # A compact side-by-side arrangement uses the same standard forest-plot grammar.
        maxn=max(nbt,nqt);fig,axes=plt.subplots(1,len(modes),figsize=(13.0 if len(modes)==2 else 7.3,max(3.8,1.8+.42*maxn)),squeeze=False)
        axes=axes.ravel()
        for ax,mode in zip(axes,modes):
            draw_one(ax,mode,df[df.MODE==mode],args.qt_scale,numeric_column=False)
        fig.subplots_adjust(left=.205 if len(modes)==2 else .34,right=.978,top=.83,bottom=.20,
                            wspace=.83 if len(modes)==2 else .4)
        fig.text(.022,.975,args.panel_label,fontsize=13.5,color=NAVY,fontweight='bold',va='top')
        fig.text(.065,.972,'Rare-variant burden associations',fontsize=11,color=NAVY,fontweight='bold',va='top')
        fig.text(.51,.038,'Gene-based ADD burden estimates; error bars denote 95% Wald confidence intervals.',
                 fontsize=7,color=GREY,ha='center',va='bottom')
    savefig(fig,Path(args.out_dir)/args.out_name,args.dpi)

def main():
    p=argparse.ArgumentParser(description='Published forest-plot design for CHARLS rare variant burden (Wang et al 2023 Fig2).')
    p.add_argument('--top-hits',required=True,help='Latest top hits TSV with fixed ADD BETA,SE')
    p.add_argument('--root',default=str(Path('rare_analysis')))
    p.add_argument('--bt05',default=None,help='Current BT 05_gene_best_corrected.tsv (optional path override)')
    p.add_argument('--qt05',default=None,help='Current QT 05_gene_best_corrected.tsv (optional path override)')
    p.add_argument('--final-pairs-mode',choices=['require','off'],default='require',
                   help='Require exact final-significant pairs (default), or off for historical preview ONLY')
    p.add_argument('--qt-pheno',default=None,help='QT phenotype file, REQUIRED if --qt-scale observed-sd')
    p.add_argument('--qt-scale',choices=['observed-sd','model'],default='observed-sd',
                   help='QT beta divided by observed SD (backward compatible), or raw model beta')
    p.add_argument('--policy',choices=['rare','final','none'],default='none',
                   help='Default none: retain all final-significant phenotypes except explicitly excluded bl_hgb')
    p.add_argument('--policy-file',default=None)
    p.add_argument('--label-map',default=None)
    p.add_argument('--test',default='ADD')
    p.add_argument('--mask',default='Protein_altering_splice')
    p.add_argument('--aaf',type=float,default=.01)
    p.add_argument('--pairs',default=None,help='Optional TSV with MODE,PHENO_CODE,GENE')
    p.add_argument('--only-add-significant',action='store_true',help='Also require fixed ADD significance; not normally necessary')
    p.add_argument('--max-per-mode',type=int,default=0,
                   help='0=plot every eligible row (default). Positive value caps rows per mode and should be disclosed.')
    p.add_argument('--layout',choices=['compact','reference'],default='compact',
                   help='compact=side-by-side; reference=vertical, with text estimates as AoU Fig.2')
    p.add_argument('--out-dir',default='figure5_effects_literature')
    p.add_argument('--out-name',default='Fig5b_burden_forest')
    p.add_argument('--panel-label',default='b')
    p.add_argument('--dpi',type=int,default=400)
    args=p.parse_args()
    style(8)
    load_label_map(args.label_map)
    plot_df=calculate_plot_rows(args)
    make_figure(plot_df,args)
    print(f'[DONE] plotted={len(plot_df)} | BT={sum(plot_df.MODE=="BT")} | QT={sum(plot_df.MODE=="QT")} | HGB=0')

if __name__=='__main__':main()
