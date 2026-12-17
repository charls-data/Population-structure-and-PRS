#!/usr/bin/env python3
# Collect disease GREML estimates

import glob
import os

import pandas as pd

# 1. 严格只适配疾病的 hsq 文件
hsq_files = sorted(glob.glob('pheno_disease_*.hsq'))

disease_dict = {
    "pheno_disease_1": "Hypertension",
    "pheno_disease_2": "Dyslipidemia",
    "pheno_disease_3": "Diabetes",
    "pheno_disease_4": "Cancer",
    "pheno_disease_5": "Lung_diseases",
    "pheno_disease_6": "Liver_diseases",
    "pheno_disease_7": "Heart_diseases",
    "pheno_disease_8": "Stroke",
    "pheno_disease_9": "Kidney_diseases",
    "pheno_disease_10": "Digestive_disease",
    "pheno_disease_11": "Emotional_problems",
    "pheno_disease_12": "Memory_related_disease",
    "pheno_disease_13": "Atrophy",
    "pheno_disease_14": "Parkinson_disease",
    "pheno_disease_15": "Arthritis",
    "pheno_disease_16": "Asthma"
}

results = pd.DataFrame()
se_vals = []

target_metrics = ["V(G)", "V(e)", "Vp", "V(G)/Vp", "logL", "logL0", "LRT", "df", "Pval", "n"]

for i, file in enumerate(hsq_files):
    # 提取文件名并映射为干净的疾病学术名称
    file_base = os.path.splitext(os.path.basename(file))[0]
    clean_prefix = "_".join(file_base.split("_")[:3])  # 处理可能存在的尾部杂质
    phen_name = disease_dict.get(clean_prefix, file_base)

    with open(file, 'r') as f:
        lines = f.readlines()

    # 动态把 hsq 文件里的指标和数值解析成字典，防止行数不一致错位
    file_data = {}
    for line in lines:
        parts = line.strip().split()
        if len(parts) >= 2 and parts[0] in target_metrics:
            file_data[parts[0]] = parts[1]
        # 提取 V(G)/Vp 这一行的 SE 值
        if len(parts) == 3 and parts[0] == "V(G)/Vp":
            se_vals.append(parts[2])

    # 按标准指标顺序提取数值
    data = [file_data.get(metric, "") for metric in target_metrics]
    results[phen_name] = data

# 恢复 index 和 SE 插入逻辑
results.index = target_metrics
results.loc['SE'] = se_vals

results.T.to_csv('heritability_disease.tsv', sep='\t', header=True)
print("Disease estimates exported.")
