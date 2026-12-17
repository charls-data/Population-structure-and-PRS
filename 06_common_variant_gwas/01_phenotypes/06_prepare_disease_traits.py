#!/usr/bin/env python3
# Prepare disease traits

import pandas as pd

df = pd.read_csv("phenotypes_formatted.csv")

df_bi = df[["sample_name", "Diagnosed_disease_1", "Diagnosed_disease_2", "Diagnosed_disease_3", "Diagnosed_disease_4", "Diagnosed_disease_5", "Diagnosed_disease_6", "Diagnosed_disease_7", "Diagnosed_disease_8", "Diagnosed_disease_9", "Diagnosed_disease_10", "Diagnosed_disease_11", "Diagnosed_disease_12_2123", "Diagnosed_disease_13", "Diagnosed_disease_14", "Diagnosed_disease_15", "Diagnosed_disease_16", "Cdisease_2", "Cdisease_3", "Cdisease_4", "Cdisease_6", "Cdisease_7", "Cdisease_8", "Cdisease_9", "Cdisease_10", "Cdisease_12_2123", "Cdisease_13", "Cdisease_14", "Cdisease_15", "Cdisease_16", "Cdisease_1", "Cdisease_5", "Cdisease_11"]]

df_bi.fillna(value = -9, inplace = True)

df_bi.to_csv("disease_traits_raw.tsv", encoding = "utf-8", index = False, sep ="\t")
