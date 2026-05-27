#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys

# ==============================================================================
CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"
# ==============================================================================

def parse_args():
    parser = argparse.ArgumentParser(description='群体遗传全维评估: GRM + 近交系数 + PIC + 有效群体大小(Ne) (外部Merge版)')

    parser.add_argument('-i', '--input_vcf', required=True, help='输入的纯 SNP VCF 文件 (.vcf.gz)')
    parser.add_argument('-g', '--group_file', required=True, help='分组文件 (第一列Sample, 第二列Group)')
    parser.add_argument('-o', '--outdir', required=True, help='输出目录')
    parser.add_argument('-p', '--prefix', default='PopGen', help='输出文件前缀')

    #  新增：染色体数量控制
    parser.add_argument('-chr', '--chr_set', type=int, help='物种的常染色体数量 (例如: 绵羊27, 牛29, 猪38)。如果不指定，将只使用 --allow-extra-chr')

    parser.add_argument('--run_ne', type=int, choices=[0,1], default=1, help='是否使用 SNeP 计算有效群体大小 Ne (1=开启, 0=关闭)')
    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='0=仅生成脚本, 1=直接执行')
    parser.add_argument('-b', '--bash_script', default='run_metrics.sh', help='生成的 Bash 脚本名')
    return parser.parse_args()

def load_software_config(conf_path):
    software_paths = {}
    if os.path.exists(conf_path):
        with open(conf_path, 'r', encoding='utf-8') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'): continue
                parts = line.split('\t')
                if len(parts) >= 2: software_paths[parts[0].strip()] = parts[1].strip()
    return software_paths

def parse_groups_for_plink(group_file, outdir):
    groups = {}
    with open(group_file, 'r', encoding='utf-8') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) < 2: continue
            sample, group = parts[0], parts[1]
            if group not in groups: groups[group] = []
            groups[group].append(sample)

    group_paths = {}
    for g_name, samples in groups.items():
        list_path = os.path.join(outdir, f"{g_name}_plink.keep")
        with open(list_path, 'w') as lf:
            for s in samples:
                lf.write(f"{s}\t{s}\n")
        group_paths[g_name] = list_path
    return groups.keys(), group_paths

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    software_paths = load_software_config(CONF_FILE)

    plink = software_paths.get('plink', 'plink')
    snep = software_paths.get('SNeP', '/home/lujun/software/SNeP_111')
    python_exe = software_paths.get('python', sys.executable)

    summary_py = software_paths.get('calc_pic_and_summarize.py', 'calc_pic_and_summarize.py')

    all_groups, group_paths = parse_groups_for_plink(args.group_file, args.outdir)
    print(f" 检测到 {len(all_groups)} 个群体")

    # 动态生成 PLINK 的染色体控制参数
    plink_chr_flags = []
    if args.chr_set:
        plink_chr_flags.extend(["--chr-set", str(args.chr_set)])
    plink_chr_flags.append("--allow-extra-chr") # 保底参数，允许未知 contig 存在

    cmds = []
    global_bfile = os.path.join(args.outdir, f"{args.prefix}_Global")

    # Step 1: VCF 转换为 PLINK 格式
    cmds.append({
        "desc": "Step 1: 将 VCF 转换为 PLINK 二进制格式", 
        "cmd": [plink, "--vcf", args.input_vcf, "--make-bed", "--out", global_bfile] + plink_chr_flags
    })

    # Step 2: 全局基因组亲缘关系矩阵 (GRM)
    cmds.append({
        "desc": "Step 2: 计算全群体的基因组亲缘关系矩阵 (GRM)", 
        "cmd": [plink, "--bfile", global_bfile, "--make-rel", "square", "--out", os.path.join(args.outdir, f"{args.prefix}_Global_GRM")] + plink_chr_flags
    })

    # Step 3: 分群体计算各项指标
    for g in all_groups:
        keep_file = group_paths[g]
        g_bfile = os.path.join(args.outdir, f"{args.prefix}_{g}")

        cmds.append({"desc": f"提取群体 [{g}] 数据", "cmd": [plink, "--bfile", global_bfile, "--keep", keep_file, "--make-bed", "--out", g_bfile] + plink_chr_flags})
        cmds.append({"desc": f"计算群体 [{g}] 近交系数 (F)", "cmd": [plink, "--bfile", g_bfile, "--het", "--out", f"{g_bfile}_het"] + plink_chr_flags})
        cmds.append({"desc": f"计算群体 [{g}] 频率分布 (用于 PIC)", "cmd": [plink, "--bfile", g_bfile, "--freq", "--out", f"{g_bfile}_freq"] + plink_chr_flags})

        if args.run_ne:
            g_ped = f"{g_bfile}_ped"
            cmds.append({"desc": f"将群体 [{g}] 转换为 PED 格式", "cmd": [plink, "--bfile", g_bfile, "--recode", "--out", g_ped] + plink_chr_flags})
            cmds.append({"desc": f"运行 SNeP 计算群体 [{g}] 有效群体大小 (Ne)", "cmd": [snep, "-threads 8" , "-ped", f"{g_ped}.ped", "-out", f"{g_bfile}_Ne"]})

    # Step 4: 调用外部 Python 脚本整合终极汇总表
    cmds.append({
        "desc": "Step 4: 调用外部工具整合数据，生成最终大表",
        "cmd": [python_exe, summary_py, ",".join(all_groups), args.outdir, args.prefix, str(args.run_ne)]
    })

    # ================= 执行模块 =================
    if args.run == 0:
        with open(args.bash_script, 'w', encoding='utf-8') as f:
            f.write("#!/bin/bash\nset -e\n\n")
            for step in cmds:
                f.write(f"echo \"=> {step['desc']}\"\n")
                if step.get("is_shell"): f.write(step['cmd'] + "\n\n")
                else: f.write(" ".join([f'"{p}"' if " " in p else p for p in step['cmd']]) + "\n\n")
        os.chmod(args.bash_script, 0o755)
        print(f"✅ 群体评估脚本已生成： {args.bash_script}")
    else:
        for step in cmds:
            print(f"\n=> {step['desc']}")
            if step.get("is_shell"): subprocess.run(step['cmd'], shell=True, check=True)
            else: subprocess.run(step['cmd'], check=True)
        print(f"\n✅ 指标已计算完毕！")
        print(f"   亲缘关系矩阵 (GRM): {args.outdir}/{args.prefix}_Global_GRM.rel")
        print(f"   汇总表大表: {args.outdir}/{args.prefix}_Global_PopGen_Metrics.txt")

if __name__ == '__main__':
    main()

