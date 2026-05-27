#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys

CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"

def parse_args():
    parser = argparse.ArgumentParser(description='选择消除定向扫描: 主控脚本 (支持动态群体过滤与并发)')

    parser.add_argument('-i', '--input_vcf', required=True, help='输入的纯 SNP VCF 文件 (.vcf.gz)')
    parser.add_argument('-g', '--group_file', required=True, help='分组文件 (两列: 样本名 分组名)')
    parser.add_argument('-c', '--compare_file', required=True, help='比较配置文件 (两列: 驯化群体[Pop1]  自然群体[Pop2])')
    parser.add_argument('-o', '--outdir', required=True, help='输出目录')
    parser.add_argument('-p', '--prefix', default='sweep', help='输出文件前缀')

    parser.add_argument('-w', '--window', type=int, default=50000, help='滑动窗口大小 (默认: 50kb)')
    parser.add_argument('-s', '--step', type=int, default=10000, help='滑动步长 (默认: 10kb)')
    
    # 新增: 动态子群体过滤参数
    parser.add_argument('--maf', type=float, default=0.0, help='子群体计算时的最低 MAF 过滤 (如 0.05，默认: 0.0 不过滤)')
    parser.add_argument('--max_missing', type=float, default=0.0, help='子群体计算时的最低基因型检出率 (如 0.8，默认: 0.0 不过滤)')

    parser.add_argument('-t', '--threads', type=int, default=4, help='并发执行的线程数 (默认: 4)')
    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='0=仅生成 Bash 脚本, 1=生成并直接执行')
    parser.add_argument('-b', '--bash_script', default='run_selection.sh', help='生成的 Bash 工作脚本名')

    return parser.parse_args()

def load_software_config(conf_path):
    software_paths = {}
    if os.path.exists(conf_path):
        with open(conf_path, 'r') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'): continue
                parts = line.split('\t')
                if len(parts) >= 2: software_paths[parts[0].strip()] = parts[1].strip()
    return software_paths

def parse_groups(group_file, outdir):
    groups = {}
    with open(group_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) < 2: continue
            sample, group = parts[0], parts[1]
            if group not in groups: groups[group] = []
            groups[group].append(sample)

    group_paths = {}
    for g_name, samples in groups.items():
        list_path = os.path.join(outdir, f"{g_name}.list")
        with open(list_path, 'w') as lf:
            lf.write("\n".join(samples) + "\n")
        group_paths[g_name] = list_path
    return groups.keys(), group_paths

def parse_comparisons(compare_file):
    pairs = []
    with open(compare_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                pairs.append((parts[0], parts[1]))
    return pairs

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    software_paths = load_software_config(CONF_FILE)

    vcftools = software_paths.get('vcftools', 'vcftools')
    python_exe = software_paths.get('python', sys.executable)

    merge_py = software_paths.get('merge_sweep_results.py', 'merge_sweep_results.py')

    all_groups, group_paths = parse_groups(args.group_file, args.outdir)
    pairs = parse_comparisons(args.compare_file)

    if not pairs:
        sys.exit("错误: 比较配置文件为空或格式不正确！")

    unique_pops = set()
    for dom, wild in pairs:
        unique_pops.add(dom)
        unique_pops.add(wild)

    for p in unique_pops:
        if p not in all_groups:
            sys.exit(f"错误: 比较文件中的群体 [{p}] 在 group 文件中找不到！")

    print(f"解析到 {len(pairs)} 组比对方向。并发线程数设置为: {args.threads}")
    
    # 动态组装过滤参数
    filter_flags = ""
    if args.maf > 0: filter_flags += f" --maf {args.maf}"
    if args.max_missing > 0: filter_flags += f" --max-missing {args.max_missing}"
    if filter_flags:
        print(f"已启用动态子群体过滤:{filter_flags}")

    vcftools_cmds = []
    merge_cmds = []

    pi_files = {}
    taj_files = {}

    # 1. 构建 Pi 和 Tajima's D 的计算命令
    for g in unique_pops:
        pi_out = os.path.join(args.outdir, f"{args.prefix}_{g}_pi")
        taj_out = os.path.join(args.outdir, f"{args.prefix}_{g}_tajima")
        pi_files[g] = f"{pi_out}.windowed.pi"
        taj_files[g] = f"{taj_out}.Tajima.D"

        # 修复了 --out 缺少空格的 Bug，并加入了 filter_flags
        cmd_pi = f"{vcftools} --gzvcf {args.input_vcf} --keep {group_paths[g]}{filter_flags} --window-pi {args.window} --window-pi-step {args.step} --out {pi_out} > /dev/null 2>&1"
        cmd_taj = f"{vcftools} --gzvcf {args.input_vcf} --keep {group_paths[g]}{filter_flags} --TajimaD {args.window} --out {taj_out} > /dev/null 2>&1"

        vcftools_cmds.append(cmd_pi)
        vcftools_cmds.append(cmd_taj)

    # 2. 构建 Fst 的计算命令
    for dom, wild in pairs:
        fst_out = os.path.join(args.outdir, f"{args.prefix}_{dom}_vs_{wild}_fst")
        final_out_fst = os.path.join(args.outdir, f"Final_Sweep_{dom}_vs_{wild}.Fst_Pi.txt")
        final_out_tjd = os.path.join(args.outdir, f"Final_Sweep_{dom}_vs_{wild}.TajimaD.txt")
        fst_file = f"{fst_out}.windowed.weir.fst"

        # Fst 是双群体联合计算，过滤标准同时应用于这两个群体构成的子集
        cmd_fst = f"{vcftools} --gzvcf {args.input_vcf} --weir-fst-pop {group_paths[dom]} --weir-fst-pop {group_paths[wild]}{filter_flags} --fst-window-size {args.window} --fst-window-step {args.step} --out {fst_out} > /dev/null 2>&1"
        vcftools_cmds.append(cmd_fst)

        # 3. 构建数据合并命令
        cmd_merge = f"{python_exe} {merge_py} {fst_file} {pi_files[dom]} {pi_files[wild]} {taj_files[dom]} {taj_files[wild]} {final_out_fst} {final_out_tjd}"
        merge_cmds.append(cmd_merge)

    # ================= 写入 Bash 脚本 =================
    bash_path = os.path.join(args.outdir, args.bash_script)
    with open(bash_path, 'w') as f:
        f.write("#!/bin/bash\nset -e\n\n")

        f.write("echo '=> [第一阶段] 正在通过 GNU parallel 并发执行 vcftools 基因组扫描...'\n")
        f.write(f"parallel -j {args.threads} << 'EOF'\n")
        for cmd in vcftools_cmds:
            f.write(cmd + "\n")
        f.write("EOF\n\n")

        f.write("echo '=> [第二阶段] 正在顺序合并五维数据表...'\n")
        for cmd in merge_cmds:
            f.write(cmd + "\n")
        f.write("\n")

        f.write("echo '所有分析任务已圆满完成！'\n")

    os.chmod(bash_path, 0o755)
    print(f"工作脚本已生成:  {bash_path}")

    if args.run == 1:
        print("正在拉起流水线...\n")
        try:
            subprocess.run(["bash", bash_path], check=True)
        except subprocess.CalledProcessError:
            print("\n❌ 错误: 流水线执行失败，请检查报错信息。")
            sys.exit(1)

if __name__ == '__main__':
    main()

