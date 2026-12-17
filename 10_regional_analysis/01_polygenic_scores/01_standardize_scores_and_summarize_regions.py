#!/usr/bin/env python3
# Standardize scores and summarize regions

import pandas as pd
import numpy as np

# 定义省份到大区的映射字典
# 北方 = 东北 + 华北 + 西北
# 其余：华东、华中、西南、岭南

PROVINCE_TO_REGION_MAP = {

# 北方：华北
    '北京': '北方', '北京市': '华北',
    '天津': '北方', '天津市': '华北',
    '河北': '北方', '河北省': '华北',
    '山西': '北方', '山西省': '华北',
    '内蒙古': '北方', '内蒙古自治区': '华北',

# 北方：东北
    '辽宁': '北方', '辽宁省': '东北',
    '吉林': '北方', '吉林省': '东北',
    '黑龙江': '北方', '黑龙江省': '东北',

# 北方：西北
    '陕西': '北方', '陕西省': '西北',
    '甘肃': '北方', '甘肃省': '西北',
    '青海': '北方', '青海省': '西北',
    '宁夏': '北方', '宁夏回族自治区': '西北',
    '新疆': '北方', '新疆维吾尔自治区': '西北',

# 华东
    '上海': '华东', '上海市': '华东',
    '江苏': '华东', '江苏省': '华东',
    '浙江': '华东', '浙江省': '华东',
    '安徽': '华东', '安徽省': '华东',
    '福建': '华东', '福建省': '华东',
    '江西': '华东', '江西省': '华东',
    '山东': '华东', '山东省': '华东',

# 华中
    '河南': '华中', '河南省': '华中',
    '湖北': '华中', '湖北省': '华中',
    '湖南': '华中', '湖南省': '华中',

# 西南
    '重庆': '西南', '重庆市': '西南',
    '四川': '西南', '四川省': '西南',
    '贵州': '西南', '贵州省': '西南',
    '云南': '西南', '云南省': '西南',
    '西藏': '西南', '西藏自治区': '西南',

# 岭南
    '广东': '岭南', '广东省': '岭南',
    '广西': '岭南', '广西壮族自治区': '岭南',
    '海南': '岭南', '海南省': '岭南'
}

def calculate_region_prs_zscore(prs_file, geo_file, trait_name):

    # 1. 读取 PRS 文件

    # 兼容空格或 tab 分隔
    prs_df = pd.read_csv(
        prs_file,
        sep=r'\s+',
        engine='python'
    )

    print("=" * 70)
    print(f"Trait: {trait_name}")
    print(f"PRS file: {prs_file}")
    print(f"PRS file samples: {len(prs_df)}")

    # 检查必要列
    if 'IID' not in prs_df.columns:
        raise ValueError(
            f"PRS 文件中找不到 IID 列。\n"
            f"当前列名为：{list(prs_df.columns)}"
        )

    if 'PRS' not in prs_df.columns:
        raise ValueError(
            f"PRS 文件中找不到 PRS 列。\n"
            f"当前列名为：{list(prs_df.columns)}"
        )

    # PRS 强制转成数值
    prs_df['PRS'] = pd.to_numeric(
        prs_df['PRS'],
        errors='coerce'
    )

    # 去掉 PRS 缺失样本
    n_before = len(prs_df)
    prs_df = prs_df.dropna(subset=['PRS']).copy()

    print(
        f"Valid PRS samples: {len(prs_df)} "
        f"(removed {n_before - len(prs_df)} missing PRS)"
    )

    # 2. 读取地域信息

    geo_df = pd.read_csv(geo_file)

    geo_df = geo_df.rename(
        columns={
            '样品名称': 'IID',
            'birthprov': 'Province'
        }
    )

    if 'IID' not in geo_df.columns:
        raise ValueError(
            f"地域文件中找不到 IID/样品名称列。\n"
            f"当前列名为：{list(geo_df.columns)}"
        )

    if 'Province' not in geo_df.columns:
        raise ValueError(
            f"地域文件中找不到 Province/birthprov 列。\n"
            f"当前列名为：{list(geo_df.columns)}"
        )

    print(f"Geo file samples: {geo_df['IID'].nunique()}")

    # 3. PRS 与地域信息合并

    merged_df = pd.merge(
        prs_df,
        geo_df[['IID', 'Province']],
        on='IID',
        how='inner'
    )

    print(f"Matched samples: {len(merged_df)}")

    # 4. 在“全国个体水平”计算 PRS Z-score
    # 注意：
    # 这里一定是在 region 分组之前进行标准化。
    # Z = (individual PRS - national mean) / national SD

    national_mean = merged_df['PRS'].mean()

    # 使用样本标准差（n-1）
    national_sd = merged_df['PRS'].std(ddof=1)

    if national_sd == 0 or np.isnan(national_sd):
        raise ValueError("PRS 标准差为 0 或 NA，无法计算 Z-score。")

    merged_df['PRS_Z'] = (
        merged_df['PRS'] - national_mean
    ) / national_sd

    # 5. 输出全国标准化情况，作为 QC

    print("\n--- National PRS reference ---")
    print(f"Raw PRS mean = {national_mean:.8f}")
    print(f"Raw PRS SD   = {national_sd:.8f}")

    print("\n--- After Z-standardization ---")
    print(f"Z-score mean = {merged_df['PRS_Z'].mean():.6f}")
    print(f"Z-score SD   = {merged_df['PRS_Z'].std(ddof=1):.6f}")

    # 6. 将省份映射到五大区域

    merged_df['Region'] = (
        merged_df['Province']
        .astype(str)
        .str.strip()
        .map(PROVINCE_TO_REGION_MAP)
    )

    unknown_provinces = (
        merged_df.loc[
            merged_df['Region'].isna(),
            'Province'
        ]
        .dropna()
        .unique()
    )

    if len(unknown_provinces) > 0:
        print(
            "\n警告：以下省份没有成功映射，将不参与区域统计："
        )
        print(unknown_provinces)

    # 7. 保留成功映射到区域的个体
    # 注意：
    # PRS_Z 已经在此之前基于全国 matched samples 计算完毕，
    # 因此不会因为这里删除未映射样本而重新改变 reference。

    region_df = merged_df.dropna(
        subset=['Region']
    ).copy()

    print(
        f"\nSamples included in regional analysis: "
        f"{len(region_df)}"
    )

    # 8. 计算各区域 Z-score 的 mean 和 median

    region_order = [
        '东北',
        '华北',
        '西北',
        '华东',
        '华中',
        '西南',
        '岭南'
    ]

    summary = (
        region_df
        .groupby('Region')
        .agg(
            N=('PRS_Z', 'size'),
            Mean_Z=('PRS_Z', 'mean'),
            Median_Z=('PRS_Z', 'median'),
            SD_Z=('PRS_Z', 'std')
        )
        .reset_index()
    )

    summary['Region'] = pd.Categorical(
        summary['Region'],
        categories=region_order,
        ordered=True
    )

    summary = (
        summary
        .sort_values('Region')
        .reset_index(drop=True)
    )

    # 9. 分别生成作图需要的两列表文件

    mean_result = summary[
        ['Region', 'Mean_Z']
    ].copy()

    median_result = summary[
        ['Region', 'Median_Z']
    ].copy()

    mean_file_name = (
        f"region_v2_prs_zmean_{trait_name}.txt"
    )

    median_file_name = (
        f"region_v2_prs_zmedian_{trait_name}.txt"
    )

    summary_file_name = (
        f"region_v2_prs_zscore_summary_{trait_name}.txt"
    )

    # 两列、tab分隔、无表头
    mean_result.to_csv(
        mean_file_name,
        sep='\t',
        index=False,
        header=False
    )

    median_result.to_csv(
        median_file_name,
        sep='\t',
        index=False,
        header=False
    )

    # 另外保存一个完整 QC 文件，有表头
    summary.to_csv(
        summary_file_name,
        sep='\t',
        index=False
    )

    # 10. 打印结果

    print("\n" + "=" * 70)
    print("Regional standardized PRS:")
    print(summary.to_string(index=False))

    print("\n输出文件：")
    print(
        f"Regional mean Z-score   : "
        f"{mean_file_name}"
    )
    print(
        f"Regional median Z-score : "
        f"{median_file_name}"
    )
    print(
        f"Full QC summary         : "
        f"{summary_file_name}"
    )

    print("=" * 70)

# Example trait

calculate_region_prs_zscore(
    'PRS_hypertension_LDpred2_Auto.txt',
    'regional_metadata.csv',
    'hypertension'
)
