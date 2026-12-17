#!/usr/bin/env bash
# Join allele frequencies and coding consequences

# 设定变量
VCF_FREQ="site_frequencies.vcf.gz"
VCF_ANNO="anno.vcf.gz"
CODING_REGEX="missense_variant|synonymous_variant|frameshift_variant|stop_gained|stop_lost|start_lost|inframe_insertion|inframe_deletion"

echo "开始 v3 版本分步统计流程..."

# Step 1: 提取频率信息 (生成带 ID 的中间文件)
# 预期耗时: 约 1-2 小时 (取决于 IO)
if [ ! -f v3_freq_extracted.tsv.gz ]; then
    echo "[Step 1] 正在提取频率信息..."
    bcftools query -f '%CHROM:%POS:%REF:%ALT\t%INFO/AC\t%INFO/AF\n' $VCF_FREQ | gzip > v3_freq_extracted.tsv.gz
    echo "Step 1 完成。"
else
    echo "检测到 v3_freq_extracted.tsv.gz，跳过 Step 1。"
fi

# Step 2: 提取注释信息 (生成带 ID 的中间文件)
# 提取 SnpEff ANN 字段中的第 2 个子字段 (Annotation)
if [ ! -f v3_anno_extracted.tsv.gz ]; then
    echo "[Step 2] 正在提取功能注释信息..."
    bcftools query -f '%CHROM:%POS:%REF:%ALT\t%INFO/ANN\n' $VCF_ANNO | \
    awk -F'\t' 'BEGIN{OFS="\t"} {split($2, first_ann, ","); split(first_ann[1], a, "|"); print $1, a[2]}' | gzip > v3_anno_extracted.tsv.gz
    echo "Step 2 完成。"
else
    echo "检测到 v3_anno_extracted.tsv.gz，跳过 Step 2。"
fi

# Step 3: 基于 ID 进行物理合并 (生成 Master 表)
# 使用 LC_ALL=C 显著提升排序和合并速度
if [ ! -f v3_master_merged.tsv.gz ]; then
    echo "[Step 3] 正在基于 ID 合并两个 VCF 的信息 (关键步骤)..."
    LC_ALL=C join -t$'\t' -1 1 -2 1 \
        <(gunzip -c v3_freq_extracted.tsv.gz) \
        <(gunzip -c v3_anno_extracted.tsv.gz) | gzip > v3_master_merged.tsv.gz
    echo "Step 3 完成。"
else
    echo "检测到 v3_master_merged.tsv.gz，跳过 Step 3。"
fi

# Step 4: 最终流式汇总统计
echo "[Step 4] 正在根据 Master 表生成最终统计小表..."
gunzip -c v3_master_merged.tsv.gz | awk -v coding_regex="$CODING_REGEX" -F'\t' '
BEGIN { OFS="\t" }
{
    id=$1; ac=$2; af=$3; effect=$4;
    split(id, id_parts, ":");
    ref=id_parts[3]; alt=id_parts[4];

    # 变异类型和长度计算 (处理 * 为 0)
    r_len = (ref == "*") ? 0 : length(ref);
    a_len = (alt == "*") ? 0 : length(alt);
    len_diff = a_len - r_len;
    type = (r_len == 1 && a_len == 1) ? "SNP" : "INDEL";

    # 功能区判定
    region = (effect ~ coding_regex) ? "Coding" : "Noncoding";

    # 频率组判定
    f_group = "Others";
    if (ac == 1) f_group = "AC = 1";
    else if (ac == 2) f_group = "AC = 2";
    else if (af != "" && af != ".") {
        af_v = af + 0;
        if (af_v <= 0.001) f_group = "AF <= 0.1%";
        else if (af_v <= 0.01) f_group = "AF 0.1% - 1%";
        else if (af_v <= 0.05) f_group = "AF 1% - 5%";
        else if (af_v > 0.05) f_group = "AF > 5%";
    }

    # 累加计数
    freq_counts[f_group SUBSEP type SUBSEP region]++;
    if (type == "INDEL" && len_diff >= -20 && len_diff <= 20) {
        indel_counts[region SUBSEP len_diff]++;
    }
}
END {
    # 输出结果 1: 频率分布表
    print "Freq_Group\tType\tRegion\tcount" > "v3_freq_summary_final.txt";
    for (k in freq_counts) {
        split(k, ks, SUBSEP); print ks[1], ks[2], ks[3], freq_counts[k] >> "v3_freq_summary_final.txt";
    }
    # 输出结果 2: Indel 长度表
    print "Region\tLength\tcount" > "v3_indellength_summary_final.txt";
    for (k in indel_counts) {
        split(k, ks, SUBSEP); print ks[1], ks[2], indel_counts[k] >> "v3_indellength_summary_final.txt";
    }
}'

echo "所有统计任务已完成！"
echo "请查看生成的文件: v3_freq_summary_final.txt 和 v3_indellength_summary_final.txt"
