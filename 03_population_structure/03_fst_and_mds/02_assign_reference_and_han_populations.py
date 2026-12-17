#!/usr/bin/env python3
# Assign reference and han populations

import pandas as pd

# 1. 处理 CHARLS 样本 (基于 population_labels.tsv)
# 显式指定编码，防止中文乱码
charls_pheno = pd.read_csv("../population_labels.tsv", sep='\t')

# 【关键修改】只保留汉族样本
charls_han = charls_pheno[charls_pheno['民族'] == '汉族'].copy()

# 定义地理区域映射逻辑
region_map = {
    'North': ['北京', '天津', '河北', '山西', '辽宁', '吉林', '黑龙江'],
    'East': ['上海', '江苏', '浙江', '安徽', '福建', '江西', '山东'],
    'Central': ['河南', '湖北', '湖南'],
    'Southwest': [ '贵州', '云南','四川', '重庆'],
    'Lingnan': ['广东', '广西'],
    'Northwest': ['陕西', '甘肃', '青海', '宁夏']
}

# 转换映射表以便查询
province_to_region = {prov: reg for reg, provs in region_map.items() for prov in provs}

def get_region(province):
    return province_to_region.get(province, "Other")

charls_han['Group'] = charls_han['出生地省份'].apply(get_region)

# 准备 CHARLS 输出列 (PLINK2 需要 #IID，这里假设 FID=IID 或只用 IID)
charls_out = charls_han[['SampleID', 'Group']].copy()
charls_out.columns = ['#IID', 'Group']

# 2. 处理 1kGP 样本 (基于 1kGP_ethnicity.txt)
kgp_pheno = pd.read_csv("../1kGP_ethnicity.txt", sep='\t', names=['#IID', 'Group'])

# 建议加入 CHB/CHS 作为汉族内部参考
target_kgp = ['KHV', 'JPT', 'CHB', 'CHS', 'CDX', 'PJL', 'CEU']
kgp_out = kgp_pheno[kgp_pheno['Group'].isin(target_kgp)]

# 3. 合并并过滤 "Other" 区域
final_pop = pd.concat([charls_out, kgp_out])
final_pop = final_pop[final_pop['Group'] != "Other"]

# 输出文件
final_pop.to_csv("pop_file_han_only.txt", sep='\t', index=False)

print(f"处理完成！")
print(f"汉族样本区域分布:\n{charls_out['Group'].value_counts()}")
print(f"1kGP 参考人群样本数:\n{kgp_out['Group'].value_counts()}")
