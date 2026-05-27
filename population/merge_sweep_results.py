#!/usr/bin/env python3
import sys
import os

if len(sys.argv) != 8:
    print("用法: python3 merge_sweep_results.py <fst> <pi_dom> <pi_wild> <taj_dom> <taj_wild> <out_fst_pi> <out_tajima>")
    sys.exit(1)

fst_file, pi1_file, pi2_file, taj1_file, taj2_file, out_fst_pi, out_tajima = sys.argv[1:8]

def get_col_index(header, possible_names):
    """根据可能的列名，动态查找它在第几列"""
    for i, col in enumerate(header):
        if col in possible_names:
            return i
    return -1

data = {}

# ================= 1. 读取 FST 文件 (构建大表基准骨架) =================
if not os.path.exists(fst_file):
    sys.exit(f"错误: 找不到 FST 文件 {fst_file}")

with open(fst_file, 'r') as f:
    header = next(f).strip().split()

    idx_chrom = get_col_index(header, ["CHROM", "CHR"])
    idx_start = get_col_index(header, ["BIN_START", "POS", "START"])
    idx_end = get_col_index(header, ["BIN_END", "END"])
    idx_fst = get_col_index(header, ["WEIGHTED_FST", "FST", "MEAN_FST"])

    # 兜底：如果 FST 跑出来只有纯粹的 4 列
    if idx_chrom == -1: idx_chrom = 0
    if idx_start == -1: idx_start = 1
    if idx_end == -1: idx_end = 2
    if idx_fst == -1: idx_fst = 3

    for line in f:
        parts = line.strip().split()
        if len(parts) > max(idx_chrom, idx_start, idx_fst):
            chrom = parts[idx_chrom]
            start = parts[idx_start]
            end = parts[idx_end] if (idx_end != -1 and len(parts) > idx_end) else "NA"
            fst = parts[idx_fst]

            if fst in ["-nan", "NaN", "NA"]: fst = "NA"
            data[(chrom, start)] = {'END': end, 'FST': fst, 'PI1': 'NA', 'PI2': 'NA', 'TAJ1': 'NA', 'TAJ2': 'NA'}

# ================= 2. 动态读取 PI 和 Tajima's D (带自动坐标纠偏) =================
def load_val(filepath, target_cols, key):
    if not os.path.exists(filepath): return
    with open(filepath, 'r') as f:
        header = next(f).strip().split()
        idx_chrom = get_col_index(header, ["CHROM", "CHR"])
        idx_start = get_col_index(header, ["BIN_START", "POS", "START"])
        idx_val = get_col_index(header, target_cols)

        if idx_val == -1: idx_val = len(header) - 1
        if idx_chrom == -1: idx_chrom = 0
        if idx_start == -1: idx_start = 1

        for line in f:
            parts = line.strip().split()
            if len(parts) > max(idx_chrom, idx_start, idx_val):
                chrom = parts[idx_chrom]
                start = parts[idx_start]
                val = parts[idx_val]

                if val in ["-nan", "NaN", "NA"]: val = "NA"

                # 完美对齐逻辑：
                if (chrom, start) in data:
                    data[(chrom, start)][key] = val
                else:
                    # 情况 B：应对 vcftools 臭名昭著的 Tajima's D 0-based 错位bug
                    try:
                        shifted_start = str(int(start) + 1)
                        if (chrom, shifted_start) in data:
                            data[(chrom, shifted_start)][key] = val
                    except ValueError:
                        pass

load_val(pi1_file, ["PI", "Pi", "pi"], 'PI1')
load_val(pi2_file, ["PI", "Pi", "pi"], 'PI2')
load_val(taj1_file, ["TajimaD", "TAJIMA", "Tajima"], 'TAJ1')
load_val(taj2_file, ["TajimaD", "TAJIMA", "Tajima"], 'TAJ2')

# ================= 3. 分别写入两个输出文件 =================
try:
    f1 = open(out_fst_pi, 'w')
    f2 = open(out_tajima, 'w')

    # 写入表头
    f1.write("CHROM\tBIN_START\tBIN_END\tWEIGHTED_FST\tPi_Dom\tPi_Wild\tRatio_Wild_over_Dom\n")
    f2.write("CHROM\tBIN_START\tBIN_END\tTajimaD_Dom\tTajimaD_Wild\n")

    for chrom, start in sorted(data.keys(), key=lambda x: (x[0], int(x[1]) if x[1].isdigit() else 0)):
        vals = data[(chrom, start)]
        pi1, pi2 = vals['PI1'], vals['PI2']
        taj1, taj2 = vals['TAJ1'], vals['TAJ2']

        # 计算 Pi Ratio
        try:
            p1_f = float(pi1)
            p2_f = float(pi2)
            ratio = p2_f / p1_f if p1_f > 0 else "NA"
            ratio_str = f"{ratio:.5f}" if ratio != "NA" else "NA"
        except ValueError:
            ratio_str = "NA"

        # 文件 1 内容 (Fst + Pi) 照常完全输出
        row1 = [chrom, start, vals['END'], vals['FST'], pi1, pi2, ratio_str]
        f1.write("\t".join(row1) + "\n")

        # 文件 2 内容 (Tajima's D) - 新增过滤逻辑
        # 如果两个群体的 Tajima's D 都是 NA，则说明该窗口没有实际值，直接跳过不写
        if taj1 != "NA" or taj2 != "NA":
            row2 = [chrom, start, vals['END'], taj1, taj2]
            f2.write("\t".join(row2) + "\n")

finally:
    f1.close()
    f2.close()

print(f"处理完成！\n文件1 (Fst+Pi): {out_fst_pi}\n文件2 (TajimaD): {out_tajima}")

