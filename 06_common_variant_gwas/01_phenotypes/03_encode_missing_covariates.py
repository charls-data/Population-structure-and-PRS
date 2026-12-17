#!/usr/bin/env python3
# Encode missing covariates

import pandas as pd

df = pd.read_csv("covariates_selected.csv")

df.fillna(value = -9, inplace = True)

df.to_csv("covariates_formatted.csv", encoding = "utf-8", index = False)
