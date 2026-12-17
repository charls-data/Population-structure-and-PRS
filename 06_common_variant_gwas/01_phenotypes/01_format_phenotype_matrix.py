#!/usr/bin/env python3
# Format phenotype matrix

import pandas as pd

df = pd.read_csv("phenotype_metadata.csv")

df_pheno = df

# encode education group
df_pheno.loc[df_pheno.Edu_Group == "Illiterate", "Edu_Group"] = 0
df_pheno.loc[df_pheno.Edu_Group == "Literate", "Edu_Group"] = 1
df_pheno.loc[df_pheno.Edu_Group == "Primary", "Edu_Group"] = 2
df_pheno.loc[df_pheno.Edu_Group == "Middle", "Edu_Group"] = 3
df_pheno.loc[df_pheno.Edu_Group == "High and Above", "Edu_Group"] = 4

# encode SRH
df_pheno.loc[df_pheno.SRH == "Very good", "SRH"] = 0
df_pheno.loc[df_pheno.SRH == "Good", "SRH"] = 1
df_pheno.loc[df_pheno.SRH == "Fair", "SRH"] = 2
df_pheno.loc[df_pheno.SRH == "Poor", "SRH"] = 3
df_pheno.loc[df_pheno.SRH == "Very poor", "SRH"] = 4

# encode hyp_bio
df_pheno.loc[df_pheno.hyp_bio == "0 No", "hyp_bio"] = 0
df_pheno.loc[df_pheno.hyp_bio == "1 Yes", "hyp_bio"] = 1

# encode BMI group
df_pheno.loc[df_pheno.BMI_group == "Underweight(BMI<18.5)", "BMI_group"] = 0
df_pheno.loc[df_pheno.BMI_group == "Normal(BMI：>=18.5-25)", "BMI_group"] = 1
df_pheno.loc[df_pheno.BMI_group == "Overweight(BMI：>=25-30)", "BMI_group"] = 2
df_pheno.loc[df_pheno.BMI_group == "Obese(BMI>=30)", "BMI_group"] = 3

# rounding
df_pheno["Smoke_ever"] = df_pheno["Smoke_ever"].astype("Int64")
df_pheno["Diagnosed_disease_1"] = df_pheno["Diagnosed_disease_1"].astype("Int64")
df_pheno["Diagnosed_disease_2"] = df_pheno["Diagnosed_disease_2"].astype("Int64")
df_pheno["Diagnosed_disease_3"] = df_pheno["Diagnosed_disease_3"].astype("Int64")
df_pheno["Diagnosed_disease_4"] = df_pheno["Diagnosed_disease_4"].astype("Int64")
df_pheno["Diagnosed_disease_5"] = df_pheno["Diagnosed_disease_5"].astype("Int64")
df_pheno["Diagnosed_disease_6"] = df_pheno["Diagnosed_disease_6"].astype("Int64")
df_pheno["Diagnosed_disease_7"] = df_pheno["Diagnosed_disease_7"].astype("Int64")
df_pheno["Diagnosed_disease_8"] = df_pheno["Diagnosed_disease_8"].astype("Int64")
df_pheno["Diagnosed_disease_9"] = df_pheno["Diagnosed_disease_9"].astype("Int64")
df_pheno["Diagnosed_disease_10"] = df_pheno["Diagnosed_disease_10"].astype("Int64")
df_pheno["Diagnosed_disease_11"] = df_pheno["Diagnosed_disease_11"].astype("Int64")
df_pheno["Diagnosed_disease_12"] = df_pheno["Diagnosed_disease_12"].astype("Int64")
df_pheno["Diagnosed_disease_13"] = df_pheno["Diagnosed_disease_13"].astype("Int64")
df_pheno["Diagnosed_disease_14"] = df_pheno["Diagnosed_disease_14"].astype("Int64")
df_pheno["Diagnosed_disease_15"] = df_pheno["Diagnosed_disease_15"].astype("Int64")
df_pheno["Diagnosed_disease_16"] = df_pheno["Diagnosed_disease_16"].astype("Int64")
df_pheno["Cataract"] = df_pheno["Cataract"].astype("Int64")
df_pheno["Glaucoma"] = df_pheno["Glaucoma"].astype("Int64")
df_pheno["Tooth_lose"] = df_pheno["Tooth_lose"].astype("Int64")
df_pheno["Dentures"] = df_pheno["Dentures"].astype("Int64")
df_pheno["Chew_ability"] = df_pheno["Chew_ability"].astype("Int64")
df_pheno["Diagnosed_Prostate"] = df_pheno["Diagnosed_Prostate"].astype("Int64")
df_pheno["balance"] = df_pheno["balance"].astype("Int64")
df_pheno["standing_fail"] = df_pheno["standing_fail"].astype("Int64")

df_pheno.to_csv("phenotypes_formatted.csv", encoding = "utf-8", index = False)
