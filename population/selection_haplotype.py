#!/usr/bin/env python3
"""
单倍型选择信号扫描流水线 v3.2 (性能巅峰版)
支持: ROH, iHS, XP-EHH, XP-nSL
终极优化: 
  - 架构解耦: 单染色体拆分、Beagle 填充、MAP提取 形成独立的 impute_jobs，确保每个组合只计算1次，杜绝资源浪费
  - selscan_jobs 彻底减负，直接调用预先生成好的公共数据
  - awk 增加 BEGIN{OFS="\\t"}，MAP 文件严格按 Tab 对齐
  - 全流程文件无损保留
"""

import argparse
import os
import subprocess
import sys
import re

CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"

# ─────────────────────────────────────────────
# 参数解析
# ─────────────────────────────────────────────
def parse_args():
    parser = argparse.ArgumentParser(
        description='单倍型选择信号扫描流水线 (ROH / iHS / XP-EHH / XP-nSL)',
        formatter_class=argparse.RawTextHelpFormatter
    )

    io = parser.add_argument_group('输入输出参数')
    io.add_argument('-i', '--input_vcf',    required=True,  help='输入的未定相纯 SNP VCF 文件 (.vcf.gz)')
    io.add_argument('-g', '--group_file',   required=True,  help='分组文件 (两列: 样本名<TAB>分组名)')
    io.add_argument('-c', '--compare_file', required=True,
                    help='比较配置文件 (两列: Pop1<TAB>Pop2)\nPop1 为靶标群体, Pop2 为参考群体')
    io.add_argument('-l', '--chrom_list',   required=True,
                    help='染色体列表或改名映射文件 (rename.list)。\n若为两列，则自动提取第二列；若为单列，则直接读取。')
    io.add_argument('-o', '--outdir',       required=True,  help='输出目录')
    io.add_argument('-p', '--prefix',       default='sweep', help='输出文件前缀 (默认: sweep)')

    mod = parser.add_argument_group('分析模块开关 (默认全部开启)')
    mod.add_argument('--no_roh',    action='store_true', help='跳过 ROH 分析')
    mod.add_argument('--no_ihs',    action='store_true', help='跳过 iHS 分析')
    mod.add_argument('--no_xpehh',  action='store_true', help='跳过 XP-EHH 分析')
    mod.add_argument('--no_xpnsl',  action='store_true', help='跳过 XP-nSL 分析')

    phase = parser.add_argument_group('Beagle 定相参数')
    phase.add_argument('--skip_phase', action='store_true', help='跳过定相步骤 (输入 VCF 已定相时使用)')
    phase.add_argument('--mem',        default='32g', help='Beagle 内存 (默认: 32g)')

    roh = parser.add_argument_group('ROH (PLINK --homozyg) 参数')
    roh.add_argument('--roh_snp',    type=int, default=50,    help='ROH 最少 SNP 数 (默认: 50)')
    roh.add_argument('--roh_kb',     type=int, default=1000,  help='ROH 最短长度 kb (默认: 1000)')
    roh.add_argument('--roh_density',type=int, default=50,    help='ROH 密度 kb/SNP (默认: 50)')
    roh.add_argument('--roh_gap',    type=int, default=1000,  help='ROH 最大 gap kb (默认: 1000)')
    roh.add_argument('--roh_window_snp', type=int, default=5, help='ROH 窗口允许杂合数 (默认: 5)')
    roh.add_argument('--roh_window_missing', type=int, default=5, help='ROH 窗口允许缺失数 (默认: 5)')

    sel = parser.add_argument_group('selscan 参数')
    sel.add_argument('--maf',        type=float, default=0.05, help='selscan 最低 MAF 过滤 (默认: 0.05)')
    sel.add_argument('--norm_bins',  type=int, default=100, help='norm 标准化分箱数 (默认: 100)')

    run = parser.add_argument_group('运行控制参数')
    run.add_argument('-t', '--threads', type=int, default=4, help='GNU Parallel 基础并发线程数 (默认: 4)')
    run.add_argument('--chrom_threads', type=int, default=4, help='染色体级别拆分及selscan并发数 (默认: 4)')
    run.add_argument('--run',  type=int, choices=[0, 1], default=1, help='0=仅生成脚本; 1=生成并执行 (默认: 1)')
    run.add_argument('-b', '--bash_script', default='run_sweep.sh', help='生成的主脚本文件名 (默认: run_sweep.sh)')

    return parser.parse_args()


# ─────────────────────────────────────────────
# 工具函数
# ─────────────────────────────────────────────
def load_software_config(conf_path):
    paths = {}
    if os.path.exists(conf_path):
        with open(conf_path) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'): continue
                parts = line.split('\t')
                if len(parts) >= 2: paths[parts[0].strip()] = parts[1].strip()
    return paths

def parse_groups(group_file, outdir):
    groups = {}
    with open(group_file) as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) < 2: continue
            sample, group = parts[0], parts[1]
            groups.setdefault(group, []).append(sample)

    group_paths = {}
    for gname, samples in groups.items():
        list_path = os.path.join(outdir, f"{gname}.samples.list")
        with open(list_path, 'w') as lf: lf.write("\n".join(samples) + "\n")
        group_paths[gname] = list_path
    return list(groups.keys()), group_paths

def parse_comparisons(compare_file):
    pairs = []
    with open(compare_file) as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2: pairs.append((parts[0], parts[1]))
    return pairs

def read_chrom_list(chrom_file):
    chroms = []
    with open(chrom_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'): continue
            parts = line.split()
            if len(parts) >= 2: chroms.append(parts[1])
            elif len(parts) == 1: chroms.append(parts[0])
    return chroms

def get_max_chr_number(chrom_list):
    max_num = 0
    for chrom in chrom_list:
        clean_chrom = re.sub(r'^[Cc][Hh][Rr]', '', chrom)
        if clean_chrom.isdigit(): max_num = max(max_num, int(clean_chrom))
    return max_num if max_num > 0 else 95

def make_roh_cmd(plink, pop_vcf, roh_out, args, max_chr):
    return (
        f"{plink} --vcf {pop_vcf} --chr-set {max_chr} --homozyg "
        f"--homozyg-snp {args.roh_snp} --homozyg-kb {args.roh_kb} "
        f"--homozyg-density {args.roh_density} --homozyg-gap {args.roh_gap} "
        f"--homozyg-window-snp 50 --homozyg-window-het {args.roh_window_snp} "
        f"--homozyg-window-missing {args.roh_window_missing} "
        f"--allow-extra-chr --out {roh_out} > {roh_out}.log 2>&1"
    )

# ─────────────────────────────────────────────
# 主函数
# ─────────────────────────────────────────────
def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    sw = load_software_config(CONF_FILE)
    beagle_jar = sw.get('beagle', 'beagle.jar')
    bcftools   = sw.get('bcftools', 'bcftools')
    plink      = sw.get('plink', 'plink')
    selscan    = sw.get('selscan', 'selscan')
    norm_bin   = sw.get('norm', 'norm')

    all_groups, group_paths = parse_groups(args.group_file, args.outdir)
    pairs = parse_comparisons(args.compare_file)
    if not pairs: sys.exit("错误: 比较配置文件为空或格式不正确！")

    unique_pops = set()
    for dom, wld in pairs:
        unique_pops.add(dom)
        unique_pops.add(wld)

    for p in unique_pops:
        if p not in all_groups: sys.exit(f"错误: 群体 [{p}] 在分组文件中找不到！")

    chroms = read_chrom_list(args.chrom_list)
    if not chroms: sys.exit("错误: 提供的染色体列表文件为空或格式错误！")
    max_chr_num = get_max_chr_number(chroms)

    phased_prefix = os.path.join(args.outdir, f"{args.prefix}_all_phased")
    phased_vcf    = f"{phased_prefix}.vcf.gz"

    beagle_cmd = (
        f"java -Xmx{args.mem} -jar {beagle_jar} gt={args.input_vcf} "
        f"out={phased_prefix} nthreads={args.threads} > {phased_prefix}_beagle.log 2>&1"
    )

    # 1. 拆分群体全基因组 VCF
    split_cmds = []
    for g in unique_pops:
        pop_vcf = os.path.join(args.outdir, f"{args.prefix}_{g}_phased.vcf.gz")
        split_cmds.append(
            f"{bcftools} view -S {group_paths[g]} {phased_vcf} -O z -o {pop_vcf} "
            f"&& {bcftools} index -t {pop_vcf} 2> {pop_vcf}.split.log"
        )

    # 2. ROH 计算
    roh_cmds = []
    if not args.no_roh:
        for g in unique_pops:
            pop_vcf = os.path.join(args.outdir, f"{args.prefix}_{g}_phased.vcf.gz")
            roh_out = os.path.join(args.outdir, f"{args.prefix}_{g}_ROH")
            roh_cmds.append(make_roh_cmd(plink, pop_vcf, roh_out, args, max_chr_num))

    # 3. 构造 impute_jobs (拆分+填充+MAP提取)，杜绝重复计算
    impute_dir = os.path.join(args.outdir, "Chr_Imputed_VCFs")
    os.makedirs(impute_dir, exist_ok=True)
    
    impute_cmds = []
    vcf_chr_dict = {}  # 记录各群体各染色体最终的 imp VCF 路径
    map_chr_dict = {}  # 记录提取出的 MAP 路径

    for g in unique_pops:
        pop_vcf = os.path.join(args.outdir, f"{args.prefix}_{g}_phased.vcf.gz")
        vcf_chr_dict[g] = {}
        map_chr_dict[g] = {}
        
        for chrom in chroms:
            # 临时和永久文件路径规划
            chr_vcf         = os.path.join(impute_dir, f"{g}_chr{chrom}_phased.vcf.gz")
            chr_imp_prefix  = os.path.join(impute_dir, f"{g}_chr{chrom}_phased.imp")
            chr_imp_vcf     = f"{chr_imp_prefix}.vcf.gz"
            chr_map         = os.path.join(impute_dir, f"{g}_chr{chrom}.map")
            
            vcf_chr_dict[g][chrom] = chr_imp_vcf
            map_chr_dict[g][chrom] = chr_map
            
            # 完美的一条龙：提取单染色体 -> Beagle 填充 -> 建索引 -> 提取 Tab 分隔的 MAP
            cmd = (
                f"{bcftools} view -r {chrom} {pop_vcf} -O z -o {chr_vcf} && "
                f"java -Xmx{args.mem} -jar {beagle_jar} gt={chr_vcf} out={chr_imp_prefix} nthreads=1 > {chr_imp_prefix}.log 2>&1 && "
                f"{bcftools} index -t {chr_imp_vcf} && "
                f"{bcftools} query -f '%CHROM\\t%CHROM:%POS\\t%POS\\n' {chr_imp_vcf} | "
                f"awk 'BEGIN{{OFS=\"\\t\"}} {{print $1, $2, $3/1000000, $3}}' > {chr_map}"
            )
            impute_cmds.append(cmd)

    impute_jobs_path = os.path.join(args.outdir, "impute_jobs.sh")
    with open(impute_jobs_path, 'w', encoding='utf-8') as jf:
        for cmd in impute_cmds: jf.write(cmd + "\n")
    os.chmod(impute_jobs_path, 0o755)

    # 4. 组织极简版 selscan 任务
    selscan_cmds = []
    merge_cmds   = []
    norm_cmds    = []

    if not args.no_ihs:
        for g in unique_pops:
            ihs_dir  = os.path.join(args.outdir, f"iHS_{g}")
            for chrom in chroms:
                out_prefix = os.path.join(ihs_dir, f"{g}_chr{chrom}_iHS")
                chr_imp_vcf = vcf_chr_dict[g][chrom]
                chr_map     = map_chr_dict[g][chrom]
                selscan_cmds.append(f"{selscan} --ihs --vcf {chr_imp_vcf} --map {chr_map} --maf {args.maf} --threads 1 --out {out_prefix} > {out_prefix}.log 2>&1")

            merged_ihs = os.path.join(args.outdir, f"{args.prefix}_{g}_iHS_merged.out")
            merge_cmds.append(f"cat {ihs_dir}/{g}_chr*_iHS.ihs.out > {merged_ihs} && echo '合并 iHS [{g}] 完成'")
            norm_cmds.append(f"{norm_bin} --ihs --files {merged_ihs} --bins {args.norm_bins} > {merged_ihs}.norm.log 2>&1 && echo 'iHS norm [{g}] 完成'")

    if not args.no_xpehh or not args.no_xpnsl:
        for dom, wld in pairs:
            pair_tag = f"{dom}_vs_{wld}"

            if not args.no_xpehh:
                xpehh_dir = os.path.join(args.outdir, f"XPEHH_{pair_tag}")
                for chrom in chroms:
                    out_prefix = os.path.join(xpehh_dir, f"{pair_tag}_chr{chrom}_XPEHH")
                    dom_imp_vcf = vcf_chr_dict[dom][chrom]
                    wld_imp_vcf = vcf_chr_dict[wld][chrom]
                    dom_map     = map_chr_dict[dom][chrom]
                    selscan_cmds.append(f"{selscan} --xpehh --vcf {dom_imp_vcf} --vcf-ref {wld_imp_vcf} --map {dom_map} --maf {args.maf} --threads 1 --out {out_prefix} > {out_prefix}.log 2>&1")

                merged_xpehh = os.path.join(args.outdir, f"{args.prefix}_{pair_tag}_XPEHH_merged.out")
                merge_cmds.append(f"cat {xpehh_dir}/{pair_tag}_chr*_XPEHH.xpehh.out > {merged_xpehh} && echo '合并 XP-EHH [{pair_tag}] 完成'")
                norm_cmds.append(f"{norm_bin} --xpehh --files {merged_xpehh} --bins {args.norm_bins} > {merged_xpehh}.norm.log 2>&1 && echo 'XP-EHH norm [{pair_tag}] 完成'")

            if not args.no_xpnsl:
                xpnsl_dir = os.path.join(args.outdir, f"XPNSL_{pair_tag}")
                for chrom in chroms:
                    out_prefix = os.path.join(xpnsl_dir, f"{pair_tag}_chr{chrom}_XPNSL")
                    dom_imp_vcf = vcf_chr_dict[dom][chrom]
                    wld_imp_vcf = vcf_chr_dict[wld][chrom]
                    dom_map     = map_chr_dict[dom][chrom]
                    selscan_cmds.append(f"{selscan} --xpnsl --vcf {dom_imp_vcf} --vcf-ref {wld_imp_vcf} --map {dom_map} --maf {args.maf} --threads 1 --out {out_prefix} > {out_prefix}.log 2>&1")

                merged_xpnsl = os.path.join(args.outdir, f"{args.prefix}_{pair_tag}_XPNSL_merged.out")
                merge_cmds.append(f"cat {xpnsl_dir}/{pair_tag}_chr*_XPNSL.xpnsl.out > {merged_xpnsl} && echo '合并 XP-nSL [{pair_tag}] 完成'")
                norm_cmds.append(f"{norm_bin} --xpnsl --files {merged_xpnsl} --bins {args.norm_bins} > {merged_xpnsl}.norm.log 2>&1 && echo 'XP-nSL norm [{pair_tag}] 完成'")

    selscan_jobs_path = os.path.join(args.outdir, "selscan_jobs.sh")
    with open(selscan_jobs_path, 'w', encoding='utf-8') as jf:
        for cmd in selscan_cmds: jf.write(cmd + "\n")
    os.chmod(selscan_jobs_path, 0o755)

    bash_path = os.path.join(args.outdir, args.bash_script)
    with open(bash_path, 'w', encoding='utf-8') as f:
        f.write("#!/bin/bash\nset -euo pipefail\n")
        f.write('echo "====== 单倍型选择信号扫描流水线 v3.2 启动 ======"\nSTART_TIME=$(date +%s)\n\n')

        all_subdirs = set()
        for g in unique_pops: all_subdirs.add(os.path.join(args.outdir, f"iHS_{g}"))
        for dom, wld in pairs:
            pair_tag = f"{dom}_vs_{wld}"
            all_subdirs.add(os.path.join(args.outdir, f"XPEHH_{pair_tag}"))
            all_subdirs.add(os.path.join(args.outdir, f"XPNSL_{pair_tag}"))
        for d in sorted(all_subdirs): f.write(f"mkdir -p {d}\n")
        f.write("\n")

        f.write("# ── 阶段 1: Beagle 定相 (全集) ──\n")
        if not args.skip_phase:
            f.write(beagle_cmd + "\n" + f"{bcftools} index -t {phased_vcf}\n\n")
        else: f.write('echo "=> 已跳过全集定相"\n\n')

        f.write("# ── 阶段 2: 群体全基因组 VCF 拆分 ──\n")
        _write_parallel_block(f, split_cmds, args.threads)

        f.write("# ── 阶段 3: ROH 扫描 ──\n")
        if roh_cmds: _write_parallel_block(f, roh_cmds, args.threads)
        else: f.write('echo "=> 已跳过 ROH"\n\n')

        f.write("# ── 阶段 4: 并发子任务 (拆分单染色体 -> Beagle 填充 -> 提取极速 MAP) ──\n")
        if impute_cmds:
            f.write(f"echo '=> 正在生成单染色体填充库库 (输出至 Chr_Imputed_VCFs 目录)...'\n")
            f.write(f"parallel -j {args.chrom_threads} < {impute_jobs_path}\n\n")

        f.write("# ── 阶段 5: 并发子任务 (读取公共预处理文件进行 selscan) ──\n")
        if selscan_cmds:
            f.write(f"echo '=> 正在极速并发执行 selscan 扫描...'\n")
            f.write(f"parallel -j {args.chrom_threads} < {selscan_jobs_path}\n\n")
        else: f.write('echo "=> 无 selscan 任务"\n\n')

        f.write("# ── 阶段 6: 合并与标准化 ──\n")
        for cmd in merge_cmds + norm_cmds: f.write(cmd + "\n")
        f.write('\nEND_TIME=$(date +%s)\nELAPSED=$(( END_TIME - START_TIME ))\n')
        f.write('echo "====== 所有分析完成！总耗时: ${ELAPSED} 秒 ======"\n')

    os.chmod(bash_path, 0o755)

    print(f"\n{'='*60}")
    print(f"  主 Bash 脚本 : {bash_path}")
    print(f"  拆分填充并发 : {impute_jobs_path} (阶段4专属)")
    print(f"  选择信号并发 : {selscan_jobs_path} (阶段5专属)")
    print(f"{'='*60}")
    if args.run == 1:
        try: subprocess.run(["bash", bash_path], check=True)
        except subprocess.CalledProcessError: sys.exit("\n❌ 流水线执行失败。")

def _write_parallel_block(f, cmds, n_jobs):
    if not cmds: return
    f.write(f"parallel -j {n_jobs} --halt soon,fail=1 << 'PARALLEL_EOF'\n")
    for cmd in cmds: f.write(cmd + "\n")
    f.write("PARALLEL_EOF\n\n")

if __name__ == '__main__':
    main()

