#!/usr/bin/env python3
# Figure 5 | Shared plotting helpers

"""Shared file parsing, phenotype policy and publication plotting defaults. Python>=3.9."""
from pathlib import Path
import os
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

NAVY='#183B53'; BLUE='#347B99'; TEAL='#1F807C'; ORANGE='#D99A4A'; RED='#B95651'
GREY='#697681'; LIGHT='#EDF2F2'; BG='#FFFFFF'; INK='#26343E'
FUNC_COLORS={'LoF':'#355C75','Missense':'#3D9790','In-frame':'#E1A54B','Splice region':'#A87591'}
CMAP=LinearSegmentedColormap.from_list('gene_signal',['#F2F5F2','#D5E8E1','#8EC3BD','#398D95','#174F65'])
CMAP.set_bad('#F1F3F3')

DISEASE={
 'Cdisease_1':'Hypertension','Cdisease_2':'Dyslipidemia','Cdisease_3':'Diabetes',
 'Cdisease_4':'Cancer','Cdisease_5':'Lung diseases','Cdisease_6':'Liver diseases',
 'Cdisease_7':'Heart diseases','Cdisease_8':'Stroke','Cdisease_9':'Kidney diseases',
 'Cdisease_10':'Digestive disease','Cdisease_11':'Emotional problems',
 'Cdisease_12':'Memory-related disease','Cdisease_12_2123':'Memory-related disease',
 'Cdisease_13':'Atrophy','Cdisease_14':'Parkinson disease',
 'Cdisease_15':'Arthritis/rheumatism','Cdisease_16':'Asthma'}
QT={
 'bl_alt':'ALT','bl_ast':'AST','bl_ggt':'GGT','bl_tbil':'Total bilirubin',
 'bl_dbil':'Direct bilirubin','bl_ibil':'Indirect bilirubin','bl_ldh':'LDH',
 'bl_bun':'BUN','bl_crea':'Creatinine','bl_ua':'Uric acid','bl_cysc':'Cystatin C',
 'bl_ldl':'LDL-C','bl_hdl':'HDL-C','bl_tg':'Triglycerides','bl_cho':'Total cholesterol',
 'bl_wbc':'WBC count','bl_mcv':'MCV','bl_plt':'Platelet count','bl_hct':'Hematocrit',
 'bl_hgb':'Hemoglobin','bl_glu':'Glucose','bl_hbalc':'HbA1c','bl_hba1c':'HbA1c',
 'bl_ck':'Creatine kinase','bl_vd':'Vitamin D'}
BT={
 'Anemia':'Anemia','VD_l':'Vitamin D deficiency','CHO_h':'High total cholesterol',
 'LDL_h':'High LDL-C','HDL_l':'Low HDL-C','TG_h':'High triglycerides',
 'BUN_h':'High BUN','UA_h':'High uric acid','UA_h2':'High uric acid (alternate)',
 'CYSc_h':'High cystatin C','CYSc_h2':'High cystatin C (alternate)',
 'CRP_h':'High CRP','Metabolic_disease':'Metabolic disease',
 'Pre_diabetes':'Prediabetes','Kidney_GFR_EPI':'eGFR (CKD-EPI)',
 'Diagnosed_hyp_conditional':'Conditional hypertension','Liquid_ab':'Abnormal blood lipid profile',
 'Chew_ability':'Chewing difficulty','Tooth_lose':'Tooth loss',
 'Diagnosed_Prostate':'Prostate condition',
 'Liver':'Liver condition','Dyslipidemia':'Dyslipidemia',
 'Diabetes':'Diabetes','Hypertension':'Hypertension','Cataract':'Cataract',
 'Glaucoma':'Glaucoma','Dentures':'Dentures','Menopause':'Menopause'}
# Phenotype exclusions for the cross-trait analysis.
# Check the phenotype selection for the specific panel before reuse.
FINAL_EXCLUDE={
 'Cdisease_1','Cdisease_2','Cdisease_3',
 'Anemia','bl_ibil','BUN_h','CHO_h','CYSc_h','HDL_l','LDL_h',
 'TG_h','UA_h','VD_l','Diagnosed_hyp_conditional','Kidney_GFR_EPI',
 'Metabolic_disease','Pre_diabetes','Dyslipidemia',
 'Liver','Cataract','Glaucoma','Diagnosed_Prostate'}
# In rare-burden review, keep biologically relevant thresholded traits but still remove
# *questionnaire/source duplicates* Cdisease_1/2/3 etc; no automatic dedup by label.
RARE_EXCLUDE={'Cdisease_1','Cdisease_2','Cdisease_3','Diagnosed_hyp_conditional'}
ALIASES={'rare_QT2_bl_hgb':'bl_hgb','MYLPF':'MYL11'}
LABEL_OVERRIDES={}

def canonical(x):
    x=str(x).strip()
    return x.removeprefix('rare_QT2_') if x.startswith('rare_QT2_') else x

def trait_label(code):
    s=canonical(code)
    return LABEL_OVERRIDES.get(s,DISEASE.get(s,QT.get(s,BT.get(s,s.replace('_',' ')))))

def load_label_map(path=None):
    LABEL_OVERRIDES.clear()
    if path:
        df=table(path); require(df,['PHENO_CODE','DISPLAY_NAME'],path)
        LABEL_OVERRIDES.update({canonical(k):v for k,v in zip(df.PHENO_CODE,df.DISPLAY_NAME) if str(v).strip()})

def gene_label(g): return ALIASES.get(str(g),str(g))

def norm_mode(v):
    s=str(v).strip().upper()
    if s not in ('BT','QT'): raise ValueError('MODE must be BT/QT, got '+s)
    return s

def table(path):
    path=Path(path)
    if not path.is_file(): raise FileNotFoundError(f'Missing input file: {path}')
    df=pd.read_csv(path,sep=None,engine='python',dtype=str,keep_default_na=False)
    df.columns=[str(x).strip().lstrip('#') for x in df.columns]
    return df

def require(df, cols, name):
    missing=set(cols)-set(df.columns)
    if missing:raise ValueError(f'{name} missing columns: {sorted(missing)}; available: {list(df.columns)}')

def numeric(s):return pd.to_numeric(s.replace('',np.nan),errors='coerce')

def load_policy(path=None, profile='final'):
    if profile not in ('final','rare','none'): raise ValueError(f'Unknown policy: {profile}')
    d={'final':FINAL_EXCLUDE,'rare':RARE_EXCLUDE,'none':set()}[profile]
    overrides={}
    if path:
        t=table(path);require(t,['PHENO_CODE','ACTION'],path)
        for _,r in t.iterrows():
            v=r.ACTION.strip().lower()
            if v not in ('keep','drop'): raise ValueError(f'Invalid ACTION {v} for {r.PHENO_CODE}')
            overrides[canonical(r.PHENO_CODE)]=v
    def allowed(code):
        x=canonical(code)
        if x in overrides:return overrides[x]=='keep'
        return x not in d
    return allowed

def with_labels(df, policy):
    df=df.copy()
    require(df,['MODE','PHENO_CODE'],'association input')
    df['MODE']=df['MODE'].map(norm_mode)
    df['CODE_ORIGINAL']=df['PHENO_CODE']
    df['PHENO_CODE']=df['PHENO_CODE'].map(canonical)
    df['PHENO_DISPLAY']=df['PHENO_CODE'].map(trait_label)
    df['POLICY_KEEP']=df['PHENO_CODE'].map(policy)
    return df

def save_audit(df,outdir,name):
    d=df[['MODE','CODE_ORIGINAL','PHENO_CODE','PHENO_DISPLAY','POLICY_KEEP']].drop_duplicates()
    d.sort_values(['MODE','PHENO_CODE']).to_csv(Path(outdir)/f'{name}_phenotype_audit.tsv',sep='\t',index=False)
    n=(~d.POLICY_KEEP).sum()
    print(f'[policy] {name}: {n} phenotype rows excluded. See audit TSV.')

def style(font=8):
    matplotlib.rcParams.update({
      'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','Liberation Sans','DejaVu Sans'],
      'font.size':font,'axes.labelcolor':INK,'axes.edgecolor':'#9EA9B0',
      'text.color':INK,'xtick.color':GREY,'ytick.color':INK,
      'axes.spines.top':False,'axes.spines.right':False,
      'axes.linewidth':.65,'xtick.major.width':.65,'ytick.major.width':.65,
      'xtick.major.size':2.6,'ytick.major.size':2.6,
      'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white',
      'figure.facecolor':'white','svg.fonttype':'none'})

def savefig(fig,stem,dpi=320):
    p=Path(stem);p.parent.mkdir(parents=True,exist_ok=True)
    for ext in ('pdf','svg','png'):
        fig.savefig(str(p)+'.'+ext,dpi=dpi,facecolor='white',bbox_inches='tight',pad_inches=.06)
    plt.close(fig)
    print('Saved',str(p)+'.{pdf,svg,png}')

def lighten(ax, axis='x'):
    ax.grid(axis=axis,color='#DCE4E4',linewidth=.6,zorder=0)
    ax.set_axisbelow(True)
    for k in ('left','bottom'):
        ax.spines[k].set_color('#BBC5C9')
