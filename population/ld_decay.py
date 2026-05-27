#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys

# ==============================================================================
# 全局配置文件路径 (V1.0 流水线统一配置)
CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"
# ==============================================================================

def parse_args():
    parser = argparse.ArgumentParser(description='连锁不平衡 (LD) 衰减分析: 按群体分离计算并自动联合绘图')

    parser.add_argument('-i', '--input_vcf', required=True, help='输入的纯 SNP VCF 文件 (.vcf.gz)')
    parser.add_argument('-g', '--group_file', required=True, help='分组文件 (两列: 样本名 分组名)')
    parser.add_argument('-o', '--outdir', required=True, help='输出目录')
    parser.add_argument('-p', '--prefix', default='LD_decay', help='输出文件前缀')

    # LD 计算参数
    parser.add_argument('-m', '--max_dist', type=int, default=300, help='计算的最大距离 (单位: kb，默认: 300)')
    parser.add_argument('-maf', '--maf', type=float, default=0.05, help='次等位基因频率过滤阈值 (默认: 0.05)')
    
    # 流程控制
    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='0=仅生成脚本, 1=直接执行')
    parser.add_argument('-b', '--bash_script', default='run_ld_decay.sh', help='生成的Bash脚本名')
    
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

def parse_groups(group_file, outdir, prefix):
    """解析分组文件，为每个组生成 PopLDdecay 专用的 SubPop 列表文件"""
    groups = {}
    with open(group_file, 'r', encoding='utf-8') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) < 2: continue
            sample, group = parts[0], parts[1]
            if group not in groups: groups[group] = []
            groups[group].append(sample)
    
    group_lists = {}
    for g_name, samples in groups.items():
        list_path = os.path.join(outdir, f"{prefix}_subpop_{g_name}.list")
        with open(list_path, 'w') as lf:
            lf.write("\n".join(samples) + "\n")
        group_lists[g_name] = list_path
        
    return groups.keys(), group_lists

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    software_paths = load_software_config(CONF_FILE)

    # 获取软件路径
    poplddecay_exe = software_paths.get('PopLDdecay', 'PopLDdecay')
    perl_exe = software_paths.get('perl', 'perl')
    plot_multi_pl = software_paths.get('Plot_MultiPop.pl', 'Plot_MultiPop.pl')

    # 解析群体并生成名单
    groups, group_lists = parse_groups(args.group_file, args.outdir, args.prefix)
    if not groups:
        sys.exit("❌ 错误: 分组文件解析失败，请检查格式 (第一列Sample，第二列Group，Tab或空格分隔)！")

    print(f" 检测到 {len(groups)} 个群体: {', '.join(groups)}")

    cmds = []
    stat_files_for_plot = []
    
    # ==================== Step 1: 循环计算每个群体的 LD 衰减 ====================
    for g_name in groups:
        subpop_file = group_lists[g_name]
        out_stat = os.path.join(args.outdir, f"{args.prefix}_{g_name}.stat.gz")
        
        cmd_ld = [
            poplddecay_exe, 
            "-InVCF", args.input_vcf,
            "-SubPop", subpop_file,
            "-MaxDist", str(args.max_dist),
            "-MAF", str(args.maf),
            "-OutStat", out_stat.replace('.stat.gz', '') # 软件内部会自动加 .stat.gz
        ]
        cmds.append({
            "desc": f"Step 1: 计算群体 [{g_name}] 的 LD 衰减数据",
            "cmd": cmd_ld
        })
        
        # 收集用于绘图的信息 (格式: stat_file \t GroupName)
        stat_files_for_plot.append(f"{out_stat}\t{g_name}")

    # ==================== Step 2: 生成联合绘图 List 并画图 ====================
    # 写出给 Plot_MultiPop.pl 吃的配置文件
    plot_list_file = os.path.join(args.outdir, f"{args.prefix}_plot_multi.list")
    with open(plot_list_file, 'w', encoding='utf-8') as f:
        f.write("\n".join(stat_files_for_plot) + "\n")

    plot_out_prefix = os.path.join(args.outdir, f"{args.prefix}_Combined_Plot")
    
    cmd_plot = [
        perl_exe, plot_multi_pl,
        "-inList", plot_list_file,
        "-output", plot_out_prefix
    ]
    
    cmds.append({
        "desc": "Step 2: 联合所有群体的 Stat 数据，绘制最终的多群落 LD 衰减折线图",
        "cmd": cmd_plot
    })

    # ==========================================================

    if args.run == 0:
        with open(args.bash_script, 'w', encoding='utf-8') as f:
            f.write("#!/bin/bash\nset -e\n\n")
            for step in cmds:
                f.write(f"echo \"=> {step['desc']}\"\n")
                if step.get("is_shell"): f.write(step['cmd'] + "\n\n")
                else: f.write(" ".join([f'"{p}"' if " " in p else p for p in step['cmd']]) + "\n\n")
        os.chmod(args.bash_script, 0o755)
        print(f"✅ 生成完毕：{args.bash_script}")
    else:
        for step in cmds:
            print(f"\n=> {step['desc']}")
            if step.get("is_shell"): subprocess.run(step['cmd'], shell=True, check=True)
            else: subprocess.run(step['cmd'], check=True)
        print(f"\n LD 衰减分析完成！")
        print(f"   单独群体的统计文件 (.stat.gz): 位于 {args.outdir}")
        print(f"   最终的联合折线图 (.pdf/.png) : {plot_out_prefix}")

if __name__ == '__main__':
    main()

