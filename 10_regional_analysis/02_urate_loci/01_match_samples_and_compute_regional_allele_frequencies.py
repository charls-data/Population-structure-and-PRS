#!/usr/bin/env python3
# Match samples and compute regional allele frequencies

"""Rebuild the CHARLS serum urate effect-size and regional-frequency plot input."""

import csv
import gzip
import math
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import chain
from pathlib import Path
from statistics import NormalDist
from tempfile import TemporaryDirectory

# 填这三条路径。基因型前缀不带 .bed 或 .pgen 扩展名。
GWAS_FILE = Path(r"gwas_cont_filt_withpca.bl_ua.glm.linear")
SAMPLE_INFO_FILE = Path(r"cohort_metadata.csv")
GENOTYPE_PREFIX = Path(r"unrelated")

PLINK2 = "plink2"                       # 不在 PATH 时可填可执行文件路径
OUTPUT_DIR = Path("urate_frequency_data")
SAMPLE_ENCODING = "utf-8-sig"           # 中文 CSV 若用 GBK 保存，可改成 gb18030
REGION_COLUMN = None                    # 有正式三地区列时填写精确列名
BIRTH_PROVINCE_COLUMN = "birthprov"      # REGION_COLUMN 为 None 时使用
HAN_COLUMN = "han"                      # 只分析汉族，1 / 1.0 / 汉族均可
P_MAX = 5e-8                            # 严格 P < P_MAX
ABCG2_COORD = ("4", 88131171)            # rs2231142，GRCh38。更换版本时需同步检查

POP_COLS = {
    "North": "pop1_North", "South": "pop2_South", "Lingnan": "pop3_Lingnan",
}
# 或在此按该分析的名单修改。未列出的省份不会被自动归入南方。
REGION_PROVINCES = {
    "North": "北京 天津 河北 山西 内蒙古 辽宁 吉林 黑龙江 甘肃 青海 陕西 新疆 西藏 宁夏",
    "South": "安徽 重庆 福建 贵州 河南 湖北 湖南 江苏 江西 四川 山东 上海 云南 浙江",
    "Lingnan": "广东 广西 海南",
}
REGION_VALUES = {
    "north": "North", "北方": "North", "北部": "North", "pop1_north": "North",
    "south": "South", "南方": "South", "南部": "South", "pop2_south": "South",
    "lingnan": "Lingnan", "岭南": "Lingnan", "pop3_lingnan": "Lingnan",
}
Z95 = NormalDist().inv_cdf(0.975)
MISSING = {"", ".", "0", "na", "nan", "null", "none", "n/a"}

@dataclass(frozen=True)
class Association:
    chrom: str
    pos: int
    marker: str
    effect: str
    other: str
    p: float
    beta: float
    lower: float
    upper: float

    @property
    def coord(self):
        return self.chrom, self.pos

    @property
    def snp(self):
        return f"chr{self.chrom}_{self.pos}"

@dataclass(frozen=True)
class AlleleCounts:
    marker: str
    ref: str
    alt: str
    ref_count: float
    alt_count: float
    observed: int

def file_with_suffix(prefix, suffix):
    return Path(str(prefix) + suffix)

def open_text(path, encoding="utf-8-sig"):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding=encoding, newline="")
    return path.open(encoding=encoding, newline="")

def whitespace_rows(path):
    with open_text(path) as file:
        header = None
        for line_number, line in enumerate(file, 1):
            if not line.strip() or line.startswith("##"):
                continue
            fields = line.split()
            if header is None:
                header = [x.lstrip("#").upper() for x in fields]
                if len(header) != len(set(header)):
                    raise ValueError(f"{path} 有重复列名。")
                continue
            if len(fields) != len(header):
                raise ValueError(f"{path} 第 {line_number} 行列数与表头不符。")
            yield dict(zip(header, fields))

def clean_id(value):
    value = (value or "").strip()
    return "" if value.casefold() in MISSING else value

def chromosome(value):
    value = value.casefold().removeprefix("chr")
    return str(int(value)) if value.isdecimal() else value

def number(value):
    try:
        result = float(value)
    except (TypeError, ValueError):
        return math.nan
    return result if math.isfinite(result) else math.nan

def choose_column(row, *names):
    for name in names:
        if name in row:
            return name
    raise ValueError("缺少字段：" + " / ".join(names))

def read_gwas(path):
    rows = iter(whitespace_rows(path))
    first = next(rows, None)
    if first is None:
        raise ValueError("GWAS 结果没有数据行。")
    chrom_col = choose_column(first, "CHROM", "CHR")
    pos_col = choose_column(first, "POS", "BP")
    id_col = choose_column(first, "ID", "SNP")
    for required in ("A1", "BETA", "P", "TEST"):
        choose_column(first, required)
    chosen, rejected = defaultdict(list), Counter()
    for row in chain((first,), rows):
        if row["TEST"].upper() != "ADD":
            continue
        chrom = chromosome(row[chrom_col])
        if not chrom.isdecimal() or not 1 <= int(chrom) <= 22:
            continue
        coord = chrom, int(row[pos_col])
        p = number(row["P"])
        if not (0 <= p <= 1 and (p < P_MAX or coord == ABCG2_COORD)):
            continue
        beta = number(row["BETA"])
        effect = clean_id(row["A1"]).upper()
        if not math.isfinite(beta) or not effect:
            rejected["缺少有效 BETA 或 A1"] += 1
            continue
        lower = number(row.get("L95", row.get("L95CI")))
        upper = number(row.get("U95", row.get("U95CI")))
        if not (lower < upper and lower <= beta <= upper):
            se = number(row.get("SE"))
            if not se > 0:
                t = number(row.get("STAT", row.get("T_STAT")))
                se = abs(beta / t) if math.isfinite(t) and t != 0 else math.nan
            lower, upper = (beta - Z95 * se, beta + Z95 * se) if se > 0 else (math.nan, math.nan)
        other = clean_id(row.get("A2") or row.get("OMITTED")).upper()
        if not other and row.get("REF") and "," not in row.get("ALT", ""):
            pair = {row["REF"].upper(), row.get("ALT", "").upper()} - {"", "."}
            if len(pair) == 2 and effect not in pair:
                rejected["A1 与 GWAS REF/ALT 不符"] += 1
                continue
            if effect in pair:
                other = next(iter(pair - {effect}), "")
        chosen[coord].append(Association(chrom, coord[1], row[id_col], effect, other, p, beta, lower, upper))
    if not chosen:
        raise ValueError("未找到可核对的常染色体 ADD 位点，请确认 GWAS 文件和 P 阈值。")
    return chosen, rejected

def genotype_source(prefix):
    datasets = [
        (["--bfile", str(prefix)], (".bed", ".bim", ".fam")),
        (["--pfile", str(prefix)], (".pgen", ".pvar", ".psam")),
        (["--pfile", str(prefix), "vzs"], (".pgen", ".pvar.zst", ".psam")),
    ]
    found = [(flags, file_with_suffix(prefix, suffixes[-1])) for flags, suffixes in datasets
             if all(file_with_suffix(prefix, suffix).is_file() for suffix in suffixes)]
    if len(found) != 1:
        raise ValueError("请指定仅对应一套完整 BED/BIM/FAM 或 PGEN/PVAR/PSAM 文件的前缀。")
    return found[0]

def participant_ids(path):
    if path.suffix == ".fam":
        with open_text(path) as file:
            return [(r[0], r[1]) for line in file if (r := line.split())]
    return [(r.get("FID", "0"), r["IID"]) for r in whitespace_rows(path)]

def province_name(value):
    return re.sub(r"(壮族自治区|维吾尔自治区|回族自治区|自治区|特别行政区|省|市)$", "", value.strip())

def read_sample_groups(path, sample_ids, *, get_missingness=None, audit_path=None):
    region_by_province = {
        name: region for region, names in REGION_PROVINCES.items() for name in names.split()
    }
    if len(region_by_province) != sum(len(s.split()) for s in REGION_PROVINCES.values()):
        raise ValueError("REGION_PROVINCES 有省份被分进了多个组。")
    dna_index, subject_index = defaultdict(set), defaultdict(set)
    field = REGION_COLUMN or BIRTH_PROVINCE_COLUMN
    with open_text(path, SAMPLE_ENCODING) as file:
        delimiter = "\t" if "\t" in file.readline() else ","
        file.seek(0)
        rows = csv.DictReader(file, delimiter=delimiter)
        rows.fieldnames = [s.strip() for s in (rows.fieldnames or [])]
        missing = {"DNA编号", "SampleID", HAN_COLUMN, field} - set(rows.fieldnames)
        if missing:
            raise ValueError("sample_info 缺少列：" + "、".join(sorted(missing)))
        for row in rows:
            dna, sample = clean_id(row["DNA编号"]), clean_id(row["SampleID"])
            raw_region = (row[field] or "").strip()
            region = (REGION_VALUES.get(raw_region.casefold()) if REGION_COLUMN
                      else region_by_province.get(province_name(raw_region)))
            han_value = (row[HAN_COLUMN] or "").strip()
            han = None if han_value.casefold() in (MISSING - {"0"}) else (
                number(han_value) == 1 or han_value == "汉族"
            )
            person = ("SampleID", sample) if sample else ("DNA", dna)
            entry = person, region, han
            if dna:
                dna_index[dna].add(entry)
            if sample:
                subject_index[sample].add(entry)

    if len(set(sample_ids)) != len(sample_ids):
        raise ValueError("基因型文件中有重复 FID/IID。请先确定每人的保留样本。")
    keep = {group: [] for group in POP_COLS}
    totals, candidates, audit = Counter(), defaultdict(list), []
    for fid, iid in sample_ids:
        rows = dna_index.get(iid)
        match = "DNA编号" if rows else "SampleID"
        rows = rows or subject_index.get(iid)
        if not rows:
            totals["未匹配"] += 1
            continue
        people = {person for person, _, _ in rows}
        regions = {region for _, region, _ in rows if region is not None}
        han_values = {han for _, _, han in rows if han is not None}
        if len(people) != 1 or len(regions) > 1 or len(han_values) > 1:
            totals["匹配有歧义"] += 1
            identifiers = ";".join(f"{kind}:{key}" for kind, key in sorted(people))
            audit.append([identifiers, ";".join(sorted(regions)), fid, iid, match, "",
                          "needs_review", "conflicting_sample_info", "", ""])
            continue
        totals[f"命中_{match}"] += 1
        person = next(iter(people))
        group = next(iter(regions), None)
        if han_values != {True}:
            totals["非汉族或han缺失"] += 1
            continue
        if not group:
            totals["地区缺失或不在映射表"] += 1
            continue
        candidates[person].append((group, (fid, iid), match))

    tied_samples = []
    for entries in candidates.values():
        if len(entries) > 1 and len({group for group, _, _ in entries}) == 1:
            preferred = [sample for _, sample, match in entries if match == "DNA编号"]
            preferred = preferred or [sample for _, sample, _ in entries]
            if len(preferred) > 1:
                tied_samples.extend(preferred)
    missingness = {}
    missingness_error = None
    if tied_samples and not totals["匹配有歧义"] and get_missingness is not None:
        try:
            missingness = get_missingness(tied_samples)
        except (OSError, KeyError, ValueError, RuntimeError) as error:
            missingness_error = error

    for (kind, person), entries in candidates.items():
        if len(entries) == 1:
            group, sample, _ = entries[0]
            keep[group].append(sample)
            continue
        totals["涉及重复的人数"] += 1
        totals["重复基因型额外记录"] += len(entries) - 1
        preferred = [sample for _, sample, match in entries if match == "DNA编号"]
        preferred = preferred or [sample for _, sample, _ in entries]
        group, _, _ = entries[0]
        selected = None
        if len({entry[0] for entry in entries}) != 1:
            totals["同一人地区冲突"] += 1
            reason = "conflicting_region"
        elif len(preferred) == 1:
            selected, = preferred
            reason = "unique_DNA_match"
        elif all(sample in missingness for sample in preferred):
            selected = min(preferred, key=lambda sample: (missingness[sample], sample))
            best_count = sum(missingness[s] == missingness[selected] for s in preferred)
            reason = "lowest_autosomal_missingness" if best_count == 1 else "missingness_tie_FID_IID_order"
        else:
            totals["同一人需复核"] += 1
            reason = "missingness_unavailable"
        if selected is not None:
            keep[group].append(selected)
        for entry_group, sample, match in entries:
            status = "needs_review" if selected is None else ("kept" if sample == selected else "excluded")
            rate = float(missingness[sample]) if sample in missingness else ""
            audit.append([f"{kind}:{person}", entry_group, *sample, match, rate, status,
                          reason, *(selected or ("", ""))])

    if audit_path is not None:
        write_tsv(audit_path, [
            "Participant_key", "Region", "FID", "IID", "Match_by", "Autosomal_missing_rate",
            "Decision", "Rule", "Kept_FID", "Kept_IID",
        ], audit)
    totals.update({group: len(ids) for group, ids in keep.items()})
    print(f"基因型样本 {len(sample_ids)}。地区与匹配统计：{dict(totals)}")
    if missingness_error is not None:
        raise RuntimeError(f"{missingness_error}\n候选样本已记录在 sample_dedup_audit.tsv。") from missingness_error
    if any(totals[key] for key in ("匹配有歧义", "同一人地区冲突", "同一人需复核")):
        raise ValueError("存在样本身份或地区冲突，或缺少去重所需缺失率。请查看样本去重核对表。")
    if not all(keep.values()):
        raise ValueError("至少一个地区没有匹配的汉族样本，请检查地区列或省份映射。")
    return keep

def write_keep(path, samples):
    with path.open("w", encoding="utf-8") as file:
        print("#FID", "IID", sep="\t", file=file)
        for fid, iid in samples:
            print(fid, iid, sep="\t", file=file)

def run_plink(command, context):
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        output = result.stdout.decode("utf-8", errors="replace")
        raise RuntimeError(f"PLINK2 {context}失败。\n{output}")

def plink_sample_missingness(executable, flags, samples, directory):
    keep = directory / "duplicate_candidates.keep"
    prefix = directory / "duplicate_candidates"
    write_keep(keep, samples)
    run_plink([
        executable, *flags, "--keep", str(keep), "--autosome",
        "--missing", "sample-only", "scols=fid,nmiss,nobs", "--out", str(prefix),
    ], "计算重复样本缺失率")
    rates = {}
    for row in whitespace_rows(file_with_suffix(prefix, ".smiss")):
        missing, observed = int(row["MISSING_CT"]), int(row["OBS_CT"])
        if 0 <= missing <= observed and observed > 0:
            rates[(row.get("FID", "0"), row["IID"])] = Fraction(missing, observed)
    return rates

def plink_counts(executable, flags, keep_groups, candidates, directory):
    ranges = directory / "positions.bed1"
    with ranges.open("w", encoding="utf-8") as file:
        for (chrom, pos) in sorted(candidates, key=lambda key: (int(key[0]), key[1])):
            print(chrom, pos, pos, f"chr{chrom}_{pos}", sep="\t", file=file)
    counts = {}
    for region, samples in keep_groups.items():
        keep = directory / f"{region}.keep"
        write_keep(keep, samples)
        prefix = directory / region
        command = [
            executable, *flags, "--keep", str(keep), "--extract", "bed1", str(ranges),
            "--min-alleles", "2", "--max-alleles", "2", "--nonfounders",
            "--freq", "counts", "cols=chrom,pos,ref,alt,reffreq,altfreq,nobs", "--out", str(prefix),
        ]
        run_plink(command, f"计算 {region} 频率")
        by_position = defaultdict(list)
        for row in whitespace_rows(file_with_suffix(prefix, ".acount")):
            coord = chromosome(row["CHROM"]), int(row["POS"])
            if coord not in candidates:
                raise ValueError(f"PLINK 返回未请求的坐标：{coord}")
            by_position[coord].append(AlleleCounts(
                row["ID"], row["REF"].upper(), row["ALT"].upper(),
                number(row["REF_CT"]), number(row["ALT_CTS"]), int(row["OBS_CT"]),
            ))
        if not by_position:
            raise ValueError(f"{region} 没有返回任何位点。请核对两侧坐标是否为同一 genome build。")
        counts[region] = by_position
    return counts

def effect_allele_counts(association, rows):
    exact = [item for item in rows if item.marker == association.marker and clean_id(item.marker)]
    compatible = [
        item for item in (exact or rows)
        if association.effect in {item.ref, item.alt}
        and (not association.other or {association.effect, association.other} == {item.ref, item.alt})
    ]
    if len(compatible) != 1:
        return "ambiguous_variant" if compatible else "no_allele_match", None
    return "ok", compatible[0]

def build_tables(candidates, counts, keep_groups):
    plot_rows, audit = [], []
    for coord, records in sorted(candidates.items(), key=lambda item: (int(item[0][0]), item[0][1])):
        used = False
        for association in sorted(set(records), key=lambda r: (r.p, r.marker, r.effect, r.other)):
            frequencies, detail, alleles = [], [], set()
            for region in POP_COLS:
                status, item = effect_allele_counts(association, counts[region].get(coord, []))
                other, effect_count, observed, freq = None, None, None, None
                if item:
                    other = item.alt if association.effect == item.ref else item.ref
                    effect_count = item.ref_count if association.effect == item.ref else item.alt_count
                    alleles.add(tuple(sorted((association.effect, other))))
                    observed = item.observed
                    if (0 < observed <= 2 * len(keep_groups[region]) and 0 <= effect_count <= observed
                            and math.isclose(item.ref_count + item.alt_count, observed, abs_tol=1e-3)):
                        freq = effect_count / observed
                    else:
                        status = "no_observations" if observed == 0 else "invalid_counts"
                frequencies.append(freq)
                detail.append([region, len(keep_groups[region]), item.marker if item else None,
                               other, effect_count, observed, freq, status])
            if len(alleles) > 1:
                plot_status = "alleles_differ_across_groups"
            elif any(f is None for f in frequencies):
                plot_status = "incomplete_frequency"
            elif association.p >= P_MAX:
                plot_status = "above_gwas_threshold"
            elif not math.isfinite(association.lower) or association.beta == 0:
                plot_status = "missing_ci_or_zero_beta"
            elif used:
                plot_status = "same_coordinate_already_in_plot"
            else:
                plot_status = "in_plot_input"
                plot_rows.append([association.snp, association.beta, association.lower,
                                  association.upper, *frequencies])
                used = True
            audit.extend([
                [association.snp, "rs2231142" if coord == ABCG2_COORD else "", association.marker,
                 association.effect, association.p, association.beta, plot_status, *group]
                for group in detail
            ])
    return plot_rows, audit

def write_tsv(path, header, rows):
    temp = file_with_suffix(path, ".tmp")
    with temp.open("w", encoding="utf-8", newline="") as file:
        output = csv.writer(file, delimiter="\t", lineterminator="\n")
        output.writerow(header)
        output.writerows(rows)
    temp.replace(path)

def main():
    executable = shutil.which(PLINK2)
    if executable is None:
        raise ValueError("找不到 PLINK2，请把它加到 PATH，或设置脚本顶部的 PLINK2。")
    flags, sample_ids_path = genotype_source(GENOTYPE_PREFIX)
    candidates, rejected = read_gwas(GWAS_FILE)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="charls_af_") as tmp:
        directory = Path(tmp)
        keep_groups = read_sample_groups(
            SAMPLE_INFO_FILE, participant_ids(sample_ids_path),
            get_missingness=lambda samples: plink_sample_missingness(executable, flags, samples, directory),
            audit_path=OUTPUT_DIR / "sample_dedup_audit.tsv",
        )
        print(f"送入频率计算 {len(candidates)} 个坐标。GWAS 跳过原因：{dict(rejected)}")
        counts = plink_counts(executable, flags, keep_groups, candidates, directory)
    plot_rows, audit = build_tables(candidates, counts, keep_groups)
    audit_header = [
        "SNP", "Target", "GWAS_ID", "Effect_allele", "GWAS_P", "BETA", "Plot_status",
        "Region", "Samples_kept", "Genotype_ID", "Other_allele", "Effect_allele_count",
        "Alleles_observed", "Effect_allele_frequency", "Frequency_status",
    ]
    write_tsv(OUTPUT_DIR / "plot_input_weighted_allele_audit.tsv", audit_header, audit)
    if ABCG2_COORD not in candidates:
        print("在 GWAS 中未找到可核验的 rs2231142 ADD 结果，请核对 build、坐标和 GWAS 结果。")
    if not plot_rows:
        raise ValueError("没有可输出的显著位点。请查看频率核对表，旧作图输入如存在仍保留。")
    output = OUTPUT_DIR / "plot_input_weighted.tsv"
    write_tsv(output, ["SNP", "BETA", "L95", "U95", *POP_COLS.values()], plot_rows)
    print(f"已输出 {len(plot_rows)} 条位点：{output}")

if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, RuntimeError) as error:
        sys.exit(f"错误：{error}")
