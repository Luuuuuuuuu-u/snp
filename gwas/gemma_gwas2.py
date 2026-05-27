#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys

# ==============================================================================
# 全局配置文件路径
CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"
# ==============================================================================

def parse_args():
    parser = argparse.ArgumentParser(description='GEMMA: GWAS 建模流水线')
    parser.add_argument('-b', '--bfile', required=True, help='PLINK 二进制文件前缀')
    parser.add_argument('-p_raw', '--raw_pheno', required=True, help='原始带 ID 表型文件')
    parser.add_argument('-outdir', '--outdir', required=True, help='输出目录')
    parser.add_argument('-o', '--prefix', default='result', help='输出前缀')
    parser.add_argument('-npc', '--num_pc', type=int, default=3, help='用于协变量的 PC 数量 (默认 3)')
    parser.add_argument('-R_script', '--plot_script', default='Manhattan_QQ_patchwork.R', help='绘图脚本路径')
    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='0=生成脚本, 1=直接执行')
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

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    software_paths = load_software_config(CONF_FILE)
    
    smartpca = software_paths.get('smartpca', 'smartpca')
    convertf = software_paths.get('convertf', 'convertf')
    gemma_exe = software_paths.get('gemma', 'gemma')
    rscript_exe = software_paths.get('Rscript', 'Rscript')

    cmds = []
    
    # --- Step 1: PLINK 转 Eigenstrat 格式 ---
    par_convert = os.path.join(args.outdir, "convertf.par")
    with open(par_convert, 'w') as f:
        f.write(f"genotypename:    {args.bfile}.bed\n")
        f.write(f"snpname:         {args.bfile}.bim\n")
        f.write(f"indivname:       {args.bfile}.fam\n")
        f.write(f"outputformat:    EIGENSTRAT\n")
        f.write(f"genotypeoutname: {args.outdir}/tmp.geno\n")
        f.write(f"snpoutname:      {args.outdir}/tmp.snp\n")
        f.write(f"indivoutname:    {args.outdir}/tmp.ind\n")
    
    cmds.append({
        "desc": "Step 1: 转换格式为 EIGENSTRAT",
        "cmd": [convertf, "-p", par_convert]
    })

    # --- Step 2: 运行 smartpca ---
    par_pca = os.path.join(args.outdir, "smartpca.par")
    evec_out = os.path.join(args.outdir, f"{args.prefix}.evec")
    eval_out = os.path.join(args.outdir, f"{args.prefix}.eval")
    with open(par_pca, 'w') as f:
        f.write(f"genotypename: {args.outdir}/tmp.geno\n")
        f.write(f"snpname:      {args.outdir}/tmp.snp\n")
        f.write(f"indivname:    {args.outdir}/tmp.ind\n")
        f.write(f"evecoutname:  {evec_out}\n")
        f.write(f"evaloutname:  {eval_out}\n")
        f.write(f"numoutevec:   10\n")  # 计算10个PC，但我们只取前N个
        f.write(f"numoutlieriter: 5\n") # 迭代5次剔除离群值
        f.write(f"outliersigmathreshold: 6.0\n") # 6倍标准差判定为离群
        f.write(f"altnormstyle: NO\n")
    
    cmds.append({
        "desc": "Step 2: 运行 smartpca (执行迭代离群值剔除)",
        "cmd": [smartpca, "-p", par_pca]
    })

    # --- Step 3: 提取 PC 并格式化为 GEMMA 协变量 (带截距 1) ---
    # 这里需要写一个逻辑，从 .evec 提取前 args.num_pc 列
    # 注意：smartpca 的 .evec 第一行是标题，第一列是 ID
    covar_path = os.path.join(args.outdir, f"{args.prefix}_smartpca_covar.txt")
    
    format_cmd = f"sed '1d' {evec_out} | awk '{{printf \"1\"; for(i=2;i<={args.num_pc}+1;i++) printf \"\\t\"$i; print \"\"}}' > {covar_path}"
    cmds.append({
        "desc": "Step 3: 提取 Eigenvectors 并格式化为 GEMMA 协变量 (添加截距项)",
        "cmd": format_cmd, "is_shell": True
    })

    # --- Step 4: 运行 GEMMA 流程 (同之前版本，但使用 smartpca 产出的协变量) ---
    # 这里省略后续对齐表型和运行 GEMMA 的重复代码，逻辑与前一版一致
    
    # ... 后续逻辑调用 gemma ...

    # 执行流程
    for step in cmds:
        print(f"\n=> {step['desc']}")
        if step.get("is_shell"): subprocess.run(step['cmd'], shell=True, check=True)
        else: subprocess.run(step['cmd'], check=True)
