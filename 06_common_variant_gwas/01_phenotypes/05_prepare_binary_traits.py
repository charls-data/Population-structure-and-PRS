#!/usr/bin/env python3
# Prepare binary traits

import pandas as pd

df = pd.read_csv("phenotypes_formatted.csv")

df_bi = df[["sample_name", "Cataract", "Glaucoma", "Tooth_lose", "Dentures", "Chew_ability", "Diagnosed_Prostate", "Menopause", "Hypertension", "Diagnosed_hyp_conditional", "Dyslipidemia", "Diabetes", "Pre_diabetes", "Kidney_GFR_EPI", "Liver", "Metabolic_disease", "BUN_h", "UA_h", "UA_h2", "Anemia", "TG_h", "LDL_h", "HDL_l", "CHO_h", "CYSc_h", "CYSc_h2", "CRP_h", "Liquid_ab", "VD_l"]]

df_bi.fillna(value = -9, inplace = True)

df_bi.to_csv("binary_traits_raw.tsv", encoding = "utf-8", index = False, sep="\t")
