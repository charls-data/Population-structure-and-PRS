#!/usr/bin/env python3
# Figure 5a | Plot gene association manhattan

"""CHARLS Fig. 5a | genome-wide rare-variant GENE-BASED Manhattan plot.

Inputs for the hierarchical Bonferroni analysis
    regenie_step2_BT_stats_v2_strict_clean/05_gene_best_corrected.tsv
    regenie_step2_QT_stats_v2_strict_clean/05_gene_best_corrected.tsv
    corresponding 03_gene_variant_summary.tsv, for number of reference genes.

The source 05 files were produced from the raw REGENIE BT/QT `.regenie.gz`
outputs and ALREADY contain CHROM, GENPOS, GENE, PHENO, and gene-level corrected
GENE_BONF_LOG10P. No setlist, raw genotypes, fasta, or variant ID parsing needed.

Background: one point per gene = greatest WITHIN-GENE-adjusted -log10(P) across
eligible phenotypes. Overlay: all strictly significant gene-phenotype pairs per
PASS_HIERARCHICAL_BONF (distinct associations; mode BT/QT encoded by color).

Important: background is a per-gene minimum across phenotypes for *display*;
not a joint omnibus across phenotypes and not corrected across phenotypes.

Dependencies: pandas, numpy, matplotlib. No additional install or API.

Run:
 python fig05a_plot_gene_association_manhattan.py --root ./rare_analysis
"""
from __future__ import annotations
import argparse
from pathlib import Path
import math
import sys
import warnings

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnnotationBbox, TextArea, VPacker

# GRCh38 primary autosomes, used only for stable chromosome spacing on the x axis.
CHROM_LENGTHS = [
    248956422,242193529,198295559,190214555,181538259,170805979,
    159345973,145138636,138394717,133797422,135086622,133275309,
    114364328,107043718,101991189,90338345,83257441,80373285,
    58617616,64444167,46709983,50818468
]
COLORS = {'BT':'#cf715a','QT':'#247e93'}
BASE_A = '#b4c1c6'
BASE_B = '#7f969e'

def cli():
    p=argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description='CHARLS all-gene Manhattan using strict Fig5-associated REGENIE summary tables')
    p.add_argument('--root',default=str(Path('rare_analysis')))
    p.add_argument('--bt-dir',default=None,help='BT stats directory containing 03 and 05 tables')
    p.add_argument('--qt-dir',default=None,help='QT stats directory containing 03 and 05 tables')
    p.add_argument('--out-prefix',default=None,help='Output prefix, default <root>/Fig5a_gene_burden_manhattan_traitlabels')
    p.add_argument('--exclude-qt',default='bl_hgb,rare_QT2_bl_hgb',
                   help='Omit QT HGB just as the earlier CHARLS Fig5a/5b did')
    p.add_argument('--exclude-bt',default='')
    p.add_argument('--alpha',type=float,default=.05)
    p.add_argument('--expected-genes',type=int,default=14,
                   help='Only a warning, never used to artificially force discoveries')
    p.add_argument('--expected-pairs',type=int,default=23,
                   help='Only a warning, never used to artificially force discoveries')
    p.add_argument('--allow-flag-mismatch',action='store_true',
                   help='Continue, using original PASS flag, when numeric threshold differs')
    p.add_argument('--dpi',type=int,default=450)
    p.add_argument('--width',type=float,default=12.1)
    p.add_argument('--height',type=float,default=4.8)
    p.add_argument('--no-labels',action='store_true')
    p.add_argument('--gene-only-labels',action='store_true',
                   help='Use original italic gene labels without phenotype sublabels')
    p.add_argument('--label-map',default=None,
                   help='Optional TSV with MODE, PHENO, SHORT_LABEL; defaults to adjacent phenotype_short_labels.tsv when present')
    p.add_argument('--max-traits-in-label',type=int,default=2,
                   help='Maximum distinct short phenotype labels per gene (remaining shown as +n)')
    return p.parse_args()

def flag_bool(s,where):
    raw=s.astype(str).str.lower().str.strip()
    mapping={'true':True,'false':False,'1':True,'0':False,'t':True,'f':False}
    bad=~raw.isin(mapping)
    if bad.any():
        raise ValueError(f'{where}: unexpected PASS_HIERARCHICAL_BONF values: {raw[bad].value_counts().to_dict()}')
    return raw.map(mapping).astype(bool)

def read_one(mode, folder, exclusions, alpha, allow_mismatch):
    pf=folder/'05_gene_best_corrected.tsv'
    vf=folder/'03_gene_variant_summary.tsv'
    for f in [pf,vf]:
        if not f.is_file():
            raise FileNotFoundError(f'Missing {f} (needed for the exact existing Fig5 significance definition).')
    header=pd.read_csv(pf,sep='\t',nrows=0).columns.tolist()
    cols=['PHENO','GENE','CHROM','GENPOS','GENE_BONF_LOG10P','PASS_HIERARCHICAL_BONF']
    missing=set(cols)-set(header)
    if missing:
        raise ValueError(f'{pf} lacks {sorted(missing)}. Full header: {header}')
    comp=pd.read_csv(vf,sep='\t',usecols=['GENE'])
    nref=int(comp.GENE.nunique())
    if len(comp)!=nref:
        raise ValueError(f'{vf}: duplicate GENE entries, cannot reproduce original multiple testing threshold')
    if not 0 < alpha < 1:
        raise ValueError('--alpha must be in (0,1)')
    threshold=-math.log10(alpha/nref)
    excluded={v.strip() for v in exclusions.split(',') if v.strip()}
    parts=[]
    total=0
    for chunk in pd.read_csv(pf,sep='\t',usecols=cols,dtype=str,chunksize=85000):
        total+=len(chunk)
        chunk['PHENO']=chunk['PHENO'].astype(str).str.strip()
        chunk['GENE']=chunk['GENE'].astype(str).str.strip()
        chunk=chunk.loc[~chunk.PHENO.isin(excluded)].copy()
        chunk['CHROM']=pd.to_numeric(chunk['CHROM'].str.replace('chr','',regex=False),errors='coerce')
        chunk['GENPOS']=pd.to_numeric(chunk['GENPOS'],errors='coerce')
        chunk['Z']=pd.to_numeric(chunk['GENE_BONF_LOG10P'],errors='coerce')
        chunk['FLAG']=flag_bool(chunk['PASS_HIERARCHICAL_BONF'],str(pf))
        invalid=chunk['FLAG'] & (~np.isfinite(chunk.Z) | (chunk.Z<0))
        if invalid.any():
            raise ValueError(f'{pf}: significant rows lack valid GENE_BONF_LOG10P')
        chunk=chunk.loc[(chunk.CHROM.between(1,22)) & (chunk.GENPOS>0) &
                        (np.isfinite(chunk.Z)) & (chunk.Z>=0) &
                        chunk.PHENO.ne('') & chunk.GENE.ne('')].copy()
        if chunk.empty:
            continue
        chunk['CHROM']=chunk['CHROM'].astype(int)
        chunk['GENPOS']=chunk['GENPOS'].astype(int)
        chunk['MODE']=mode
        parts.append(chunk[['MODE','PHENO','GENE','CHROM','GENPOS','Z','FLAG']])
    if not parts:
        raise ValueError(f'No usable records in {pf}')
    df=pd.concat(parts,ignore_index=True)
    dupe=df.duplicated(['MODE','PHENO','GENE'],keep=False)
    if dupe.any():
        raise ValueError(f'Duplicate (mode, phenotype, gene) in 05, sample:\n'+
                         df.loc[dupe,['MODE','PHENO','GENE']].head(8).to_string(index=False))
    numeric=df.Z>=threshold-1e-10
    mismatches=(df.FLAG!=numeric)
    if mismatches.any():
        message=(f'{mode}: {int(mismatches.sum())} original significance flag(s) disagree with '
                 f'alpha/{nref} threshold (-log10P {threshold:.4f}). '
                 'This mirrors the existing Fig5 validation check.')
        if not allow_mismatch:
            raise ValueError(message+' Review source or rerun with --allow-flag-mismatch if intentional.')
        warnings.warn(message+' Keeping authoritative flags as requested.')
    print(f'[INFO] {mode}: read {total:,} rows; usable {len(df):,}; '
          f'{df.GENE.nunique():,} genes; {df.PHENO.nunique()} phenotypes; '
          f'strict pairs {int(df.FLAG.sum())}; reference N_genes={nref:,}; threshold={threshold:.4f}',flush=True)
    return df, nref, threshold

def coordinate_and_background(df):
    # Gene coordinates are supplied by 05: REGENIE CHROM / GENPOS, not ALT_REF ID parsing.
    bychr=df.groupby('GENE').CHROM.nunique()
    if (bychr>1).any():
        bad=bychr[bychr>1].index.tolist()[:8]
        raise ValueError(f'Genes on multiple chromosomes in 05: {bad}. Check merged data.')
    spread=df.groupby('GENE').GENPOS.agg(lambda x: int(x.max())-int(x.min()))
    big=spread[spread>1_000_000]
    if len(big):
        warnings.warn(f'{len(big)} genes have >1 Mb difference in GENPOS across rows; example {big.head().to_dict()}')
    gp=(df.groupby('GENE',as_index=False)
        .agg(CHROM=('CHROM','first'),GENPOS=('GENPOS','median'),
             Z=('Z','max'),N_TRAITS=('PHENO','nunique')))
    gp['GENPOS']=gp.GENPOS.astype(int)
    return gp

def offsets_and_centers():
    gap=3_000_000
    offsets={};centers={};bounds=[];run=0
    for chrom,length in enumerate(CHROM_LENGTHS,1):
        offsets[chrom]=run
        centers[chrom]=run+length/2
        bounds.append((run,run+length))
        run+=length+gap
    return offsets,centers,bounds

# Short trait concepts. Binary and quantitative measurements of the same trait
# can share a label (e.g. LDL_h and bl_ldl -> LDL-C), without collapsing any
# plotted gene–trait associations. These defaults match CHARLS Fig.5 results.
DEFAULT_SHORT_NAMES = {
    ('BT','Anemia'):'Anemia', ('BT','VD_l'):'Low vitamin D',
    ('BT','LDL_h'):'LDL-C', ('BT','CHO_h'):'TC',
    ('BT','CYSc_h2'):'Cystatin C',
    ('QT','bl_mcv'):'MCV', ('QT','bl_ua'):'Uric acid',
    ('QT','bl_dbil'):'DBIL', ('QT','bl_hdl'):'HDL-C',
    ('QT','bl_ldl'):'LDL-C', ('QT','bl_cho'):'TC',
    ('QT','bl_ast'):'AST', ('QT','bl_hct'):'HCT',
}

def read_short_names(path):
    mapping=DEFAULT_SHORT_NAMES.copy()
    if path is None:
        adjacent=Path(__file__).with_name('phenotype_short_labels.tsv')
        path=adjacent if adjacent.exists() else None
    if path is not None:
        d=pd.read_csv(path,sep='\t',dtype=str,keep_default_na=False)
        necessary={'MODE','PHENO','SHORT_LABEL'}
        if not necessary.issubset(d.columns):
            raise ValueError(f'--label-map must have {sorted(necessary)} columns: {path}')
        for _,r in d.iterrows():
            k=(r.MODE.strip().upper(),r.PHENO.strip())
            if k[0] not in ('BT','QT') or not all(k) or not r.SHORT_LABEL.strip():
                raise ValueError(f'Invalid phenotype label mapping: {r.to_dict()}')
            mapping[k]=r.SHORT_LABEL.strip()
    return mapping

def phenotype_summaries(sig, short_names, max_labels=2):
    if max_labels<1:
        raise ValueError('--max-traits-in-label must be >= 1')
    summaries={}
    for gene,gr in sig.groupby('GENE',sort=False):
        # Order by adjusted significance, and collapse only label text, not data.
        ranked=gr.sort_values(['Z','MODE','PHENO'],ascending=[False,True,True])
        distinct=[]
        for _,r in ranked.iterrows():
            key=(str(r.MODE),str(r.PHENO))
            name=short_names.get(key,str(r.PHENO).removeprefix('bl_'))
            if name not in distinct:
                distinct.append(name)
        shown=distinct[:max_labels]
        remain=len(distinct)-len(shown)
        text=', '.join(shown)
        if remain:
            text+=f' +{remain}'
        summaries[gene]=text
    return summaries

def add_compact_gene_labels(ax, fig, sig, args):
    """Place two-tier callouts, with deterministic overlap-aware adjustments."""
    label_map=read_short_names(args.label_map)
    summaries=phenotype_summaries(sig,label_map,args.max_traits_in_label)
    top=(sig.sort_values('Z',ascending=False).drop_duplicates('GENE')
         .sort_values('Z',ascending=False))

    # Pre-draw ensures annotation positions and legend can be measured in pixels.
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    axes_bbox=ax.get_window_extent(renderer)
    leg=ax.get_legend()
    reserved=[leg.get_window_extent(renderer)] if leg is not None else []
    placed=[]
    audit=[]
    # Two-dimensional candidates: prefer close and above the peak; allow lateral
    # moves in dense loci (especially chr4), but do not relocate genomic points.
    deltas=[(0,9),(-18,22),(18,22),(-35,12),(35,12),
            (-55,31),(55,31),(-25,43),(25,43),
            (-75,18),(75,18),(-40,56),(40,56),
            (0,49),(-80,38),(80,38),(0,68)]

    for _,r in top.iterrows():
        gene=str(r.GENE)
        xy=(float(r.X),float(r.Z))
        gene_text=TextArea(gene,textprops={'fontsize':8.4,'fontstyle':'italic',
                                           'color':'#243a47','weight':'medium'})
        children=[gene_text]
        if not args.gene_only_labels:
            children.append(TextArea(summaries[gene],textprops={'fontsize':7.0,
                                                                'color':'#536a75'}))
        block=VPacker(children=children,align='center',pad=0,sep=1)
        chosen=None;best=None
        for dx,dy in deltas:
            ab=AnnotationBbox(block,xy,xybox=(dx,dy),xycoords='data',
                 boxcoords='offset points',box_alignment=(.5,0),frameon=True,
                 bboxprops={'facecolor':'white','edgecolor':'none','alpha':.91,'boxstyle':'round,pad=0.10'},
                 arrowprops={'arrowstyle':'-','lw':.42,'color':'#a0adb5'},
                 annotation_clip=False,zorder=8)
            ax.add_artist(ab)
            fig.canvas.draw()
            # annotation bbox rather than arrow line: collision measures the
            # actual label rectangle, not the connection segment.
            bb=ab.offsetbox.get_window_extent(renderer)
            safe=(bb.x0>=axes_bbox.x0-8 and bb.x1<=axes_bbox.x1+8 and
                  bb.y0>=axes_bbox.y0+4 and bb.y1<=axes_bbox.y1+14)
            collision=sum(bb.padded(4).overlaps(b.padded(4)) for b in placed+reserved)
            score=(1000 if not safe else 0)+collision*200 + abs(dx)*.16+dy*.14
            if best is None or score<best[0]:
                best=(score,(dx,dy))
            ab.remove()
            if safe and collision==0:
                chosen=(dx,dy)
                break
        if chosen is None:
            chosen=best[1]
            print(f'[WARN] Label placement for {gene}: no collision-free candidate; using best offset {chosen}',flush=True)
        ab=AnnotationBbox(block,xy,xybox=chosen,xycoords='data',
             boxcoords='offset points',box_alignment=(.5,0),frameon=True,
             bboxprops={'facecolor':'white','edgecolor':'none','alpha':.91,'boxstyle':'round,pad=0.10'},
             arrowprops={'arrowstyle':'-','lw':.42,'color':'#a0adb5'},
             annotation_clip=False,zorder=8)
        ax.add_artist(ab)
        fig.canvas.draw()
        placed.append(ab.offsetbox.get_window_extent(renderer))
        audit.append({'GENE':gene,'PHENOTYPE_LABEL':summaries[gene],
                      'N_SIGNIFICANT_PAIRS':int((sig.GENE==gene).sum()),
                      'OFFSET_X_PT':chosen[0],'OFFSET_Y_PT':chosen[1]})
    return pd.DataFrame(audit).sort_values('GENE')

def plot(all_genes, all_rows, sig, thresholds, out, args):
    offsets,centers,bounds=offsets_and_centers()
    gp=all_genes.copy()
    gp['X']=gp.GENPOS+gp.CHROM.map(offsets)
    sg=sig.copy()
    sg['X']=sg.GENPOS+sg.CHROM.map(offsets)

    # Small horizontal spread only for multiple significant traits of exactly the same gene.
    # It is for visibility, NOT a change to genomic position.
    sizes=sg.groupby('GENE').size()
    jitter={}
    for gene,sub in sg.groupby('GENE',sort=False):
        sub=sub.sort_values(['MODE','PHENO'])
        n=len(sub)
        shifts=np.linspace(-0.005,0.005,n)*CHROM_LENGTHS[int(sub.CHROM.iloc[0])-1] if n>1 else np.zeros(1)
        for ix,d in zip(sub.index,shifts):
            jitter[ix]=float(d)
    sg['XP']=sg.index.map(jitter).astype(float)+sg.X

    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,
                         'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none'})
    fig,ax=plt.subplots(figsize=(args.width,args.height),facecolor='white')
    fig.subplots_adjust(left=.065,right=.985,bottom=.18,top=.90)
    for i,((lo,hi)) in enumerate(bounds):
        if i%2==1:
            ax.axvspan(lo,hi,facecolor='#f1f5f5',alpha=.85,zorder=0,linewidth=0)
    for i in range(1,23):
        sub=gp.loc[gp.CHROM==i]
        if not sub.empty:
            ax.scatter(sub.X,sub.Z,c=BASE_A if i%2 else BASE_B,
                       s=5.9,alpha=.70,edgecolors='none',rasterized=True,zorder=1)

    # BT/QT are the ONLY colors. Multiple masks/traits are displayed with their
    # strictly corrected best gene-phenotype scores from source 05.
    for mode,marker,legend in [('BT','o','Binary traits'),('QT','D','Quantitative traits')]:
        ss=sg.loc[sg.MODE==mode]
        if not ss.empty:
            ax.scatter(ss.XP,ss.Z,s=37 if mode=='BT' else 33,marker=marker,
                       c=COLORS[mode],edgecolors='white',linewidths=.65,
                       alpha=.98,zorder=5,label=legend)

    # Same Bonferroni logic as source 05: within gene across tested rows,
    # then divide 0.05 by the number of reference genes in the matching summary.
    uniq_thresholds=sorted(set(round(x,6) for x in thresholds))
    if len(uniq_thresholds)==1:
        thr=uniq_thresholds[0]
        ax.axhline(thr,color='#bd514a',lw=1.05,ls=(0,(5,3)),zorder=3,
                   label='Hierarchical Bonferroni threshold')
    else:
        for k,thr in enumerate(uniq_thresholds):
            ax.axhline(thr,color='#bd514a',lw=1.0,ls=(0,(4,3)),alpha=.65,
                       label='Mode-specific Bonferroni thresholds' if k==0 else '_nolegend_')

    # Labels are added last, after axis limits and legend are finalized,
    # so collision detection operates in actual rendered pixels.
    ax.set_xticks([centers[x] for x in range(1,23)])
    ax.set_xticklabels([str(x) for x in range(1,23)])
    ax.set_xlim(bounds[0][0],bounds[-1][1])
    ax.set_ylim(0,max(float(gp.Z.max()),float(sg.Z.max()))+7)
    ax.set_ylabel(r'Gene-adjusted $-\log_{10}(P)$',fontsize=10)
    ax.set_xlabel('Chromosome (GRCh38)',fontsize=9)
    ax.tick_params(axis='x',length=0,pad=6,labelsize=8)
    ax.tick_params(axis='y',labelsize=8)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_color('#c7d2d8')
    ax.spines['left'].set_color('#c7d2d8')
    ax.grid(axis='y',color='#e2e9eb',lw=.5,alpha=.75,zorder=0)
    ax.legend(loc='upper right',frameon=False,ncol=1,fontsize=8,
              handletextpad=.5,labelspacing=.35)
    label_audit=None
    if not args.no_labels:
        label_audit=add_compact_gene_labels(ax,fig,sg,args)
    if label_audit is not None:
        label_audit.to_csv(str(out)+'.labels.tsv',sep='\t',index=False)
    # Important semantic note for scientific interpretation.
    fig.text(.064,.06,
             f'{len(gp):,} tested genes; {sg.GENE.nunique()} significant genes / {len(sg)} gene–trait associations. '
             'Best gene-adjusted P per gene across tested traits; colors denote strictly significant associations.',
             fontsize=7.25,color='#576971')
    fig.savefig(str(out)+'.png',dpi=args.dpi,bbox_inches='tight',facecolor='white')
    fig.savefig(str(out)+'.pdf',bbox_inches='tight',facecolor='white')
    fig.savefig(str(out)+'.svg',bbox_inches='tight',facecolor='white')
    plt.close(fig)
    gp[['GENE','CHROM','GENPOS','Z','N_TRAITS']].rename(columns={'Z':'MAX_GENE_BONF_LOG10P'}).to_csv(
        str(out)+'.all_genes.tsv',sep='\t',index=False)
    sig[['MODE','PHENO','GENE','CHROM','GENPOS','Z']].rename(columns={'Z':'GENE_BONF_LOG10P'}).to_csv(
        str(out)+'.significant_pairs.tsv',sep='\t',index=False)

def main():
    a=cli()
    root=Path(a.root).expanduser()
    bt=Path(a.bt_dir).expanduser() if a.bt_dir else root/'regenie_step2_BT_stats_v2_strict_clean'
    qt=Path(a.qt_dir).expanduser() if a.qt_dir else root/'regenie_step2_QT_stats_v2_strict_clean'
    out=Path(a.out_prefix).expanduser() if a.out_prefix else root/'Fig5a_gene_burden_manhattan_traitlabels'
    out.parent.mkdir(parents=True,exist_ok=True)
    b,bn,bt_thr=read_one('BT',bt,a.exclude_bt,a.alpha,a.allow_flag_mismatch)
    q,qn,qt_thr=read_one('QT',qt,a.exclude_qt,a.alpha,a.allow_flag_mismatch)
    df=pd.concat([b,q],ignore_index=True)
    sig=df.loc[df.FLAG].copy()
    if sig.empty:
        raise ValueError('No significant gene-trait pairs in the selected source 05 tables.')
    if df.duplicated(['MODE','PHENO','GENE']).any():
        raise ValueError('Duplicate association keys across the merged BT/QT results.')
    gp=coordinate_and_background(df)
    if len(gp)<10000:
        warnings.warn(f'Only {len(gp)} background genes observed; verify these are full 05 tables not significant-only tables.')
    n_gene=sig.GENE.nunique()
    n_pair=len(sig)
    print(f'[CHECK] background={len(gp):,}; significant genes={n_gene}; significant pairs={n_pair}',flush=True)
    if (n_gene,n_pair)!=(a.expected_genes,a.expected_pairs):
        warnings.warn('Number of highlighted hits differs from previous Figure 5 '+
                      f'(expected {a.expected_genes}/{a.expected_pairs}, observed {n_gene}/{n_pair}). '+
                      'Check dataset versions, QT HGB exclusion and original Fig5 source inputs. '+
                      'No hits have been fabricated or removed to force agreement.')
    plot(gp,df,sig,[bt_thr,qt_thr],out,a)
    print(f'[DONE] {out}.png, .pdf, .svg, .all_genes.tsv, .significant_pairs.tsv',flush=True)

if __name__=='__main__':
    main()
