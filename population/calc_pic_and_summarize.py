#!/usr/bin/env python3
import sys, os

groups = sys.argv[1].split(',')
outdir = sys.argv[2]
prefix = sys.argv[3]
run_ne = int(sys.argv[4])

summary_file = os.path.join(outdir, f"{prefix}_Global_PopGen_Metrics.txt")

with open(summary_file, 'w') as out:
    header = "Population\\tSample_Size\\tObs_Het(Ho)\\tExp_Het(He)\\tInbreeding_F\\tAvg_PIC"
    if run_ne: header += "\\tRecent_Ne"
    out.write(header + "\\n")

    for g in groups:
        # 1. 解析 PLINK .het 计算杂合度与近交系数
        het_file = os.path.join(outdir, f"{prefix}_{g}_het.het")
        sum_ho = sum_he = sum_f = 0
        cnt_het = 0
        if os.path.exists(het_file):
            with open(het_file) as f:
                next(f) # skip header
                for line in f:
                    parts = line.strip().split()
                    if len(parts) >= 5:
                        o_hom, e_hom, n_nm, f_val = float(parts[2]), float(parts[3]), float(parts[1]), float(parts[4])
                        ho = (n_nm - o_hom) / n_nm
                        he = (n_nm - e_hom) / n_nm
                        sum_ho += ho; sum_he += he; sum_f += f_val; cnt_het += 1
        
        avg_ho = sum_ho / cnt_het if cnt_het > 0 else 0
        avg_he = sum_he / cnt_het if cnt_het > 0 else 0
        avg_f = sum_f / cnt_het if cnt_het > 0 else 0

        # 2. 解析 PLINK .frq 计算 PIC
        freq_file = os.path.join(outdir, f"{prefix}_{g}_freq.frq")
        sum_pic = 0
        cnt_pic = 0
        if os.path.exists(freq_file):
            with open(freq_file) as f:
                next(f)
                for line in f:
                    parts = line.strip().split()
                    if len(parts) >= 5 and parts[4] != "NA":
                        p = float(parts[4])
                        q = 1.0 - p
                        # PIC for biallelic = 1 - (p^2+q^2) - 2*p^2*q^2 = 2*p*q*(1 - p*q)
                        pic = 2 * p * q * (1 - p * q)
                        sum_pic += pic
                        cnt_pic += 1
        avg_pic = sum_pic / cnt_pic if cnt_pic > 0 else 0

        # 3. 解析 SNeP 输出提取最近世代的 Ne
        ne_val = "NA"
        if run_ne:
            ne_file = os.path.join(outdir, f"{prefix}_{g}_Ne.Ne")
            if os.path.exists(ne_file):
                with open(ne_file) as f:
                    lines = f.readlines()
                    if len(lines) > 1:
                        # SNeP 最后一行通常是最新的历史世代 (距离最小)
                        last_line = lines[-1].strip().split()
                        if len(last_line) >= 2:
                            ne_val = last_line[1] # Ne 这一列

        # 4. 写入总表
        res = f"{g}\\t{cnt_het}\\t{avg_ho:.4f}\\t{avg_he:.4f}\\t{avg_f:.4f}\\t{avg_pic:.4f}"
        if run_ne: res += f"\\t{ne_val}"
        out.write(res + "\\n")
