#!/usr/bin/env python3
# Extract covariates

import pandas as pd

df = pd.read_csv("covariate_metadata.csv")

df_sub = df[["sample_name", "Gender", "Age", "Body_Mass_Index", "Smoke_status", "Smoke_current", "Drink_current"]]

df_sub.to_csv("covariates_selected.csv", encoding = "utf-8", index = False)
