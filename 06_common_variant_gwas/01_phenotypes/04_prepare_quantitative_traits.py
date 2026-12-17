#!/usr/bin/env python3
# Prepare quantitative traits

import pandas as pd

na_val = ['NA','N/A','missing','',' ', '-']
df = pd.read_csv("phenotype_metadata.csv", na_values=na_val, dtype={"sample_name": str})

df_sub = df[["sample_name", "bl_wbc", "bl_hgb", "bl_hct", "bl_mcv", "bl_plt", "bl_hbalc", "bl_tbil", "bl_dbil", "bl_ibil", "bl_ggt", "bl_ldh", "bl_ck", "bl_alt", "bl_ast", "bl_vd", "bl_tg", "bl_crea", "bl_bun", "bl_hdl", "bl_ldl", "bl_cho", "bl_glu", "bl_ua", "bl_cysc", "bl_crp"]]

df = df_sub
## for wgs
df_id2 = pd.read_table("sample_linkage.tsv", sep="\t", dtype={"sample_name": str, "vcf_id": str})
df_pheno = pd.merge(df_id2, df, on = "sample_name")

df_uniq = df_pheno.drop_duplicates(subset="vcf_id").copy()

# Estimate the IQR from observed measurements only. Keep identifiers unchanged.
for column in df_sub.columns.drop("sample_name"):
    values = pd.to_numeric(df_uniq[column], errors="coerce").replace(-9, float("nan")).round(5)
    Q1, Q3 = values.quantile([0.25, 0.75])
    IQR = Q3 - Q1
    if pd.notna(IQR) and IQR > 0:
        values = values.mask((values < Q1 - 1.5 * IQR) | (values > Q3 + 1.5 * IQR))
    df_uniq[column] = values.fillna(-9)

df_uniq.to_csv("quantitative_traits_raw.tsv", encoding = "utf-8", sep = "\t", index = False)
