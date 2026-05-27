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
    parser = argparse.ArgumentParser(description='GEMMA: GWAS 建模流水线 (修复 K 矩阵表型过滤版)')
    
    # 基础输入
    parser.add_argument('-b', '--bfile', required=True, help='PLINK 二进制文件前缀')
    parser.add_argument('-p_raw', '--raw_pheno', required=True, help='原始表型文件 (第1列为样本名，后续列为表型值)')
    parser.add_argument('-c', '--covar', required=True, help='协变量文件 (脚本会自动添加截距1)')
    
    # 路径与前缀
    parser.add_argument('-outdir', '--outdir', required=True, help='输出目录路径')
    parser.add_argument('-o', '--prefix', default='result', help='输出文件前缀 (默认: result)')
    parser.add_argument('-R_script', '--plot_script', default='Manhattan_QQ_patchwork.R', help='R绘图脚本路径')
    
    # 流程控制
    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='0=仅生成脚本, 1=直接执行')
    parser.add_argument('-sh', '--bash_script', default='run_gemma.sh', help='生成的Bash脚本名')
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

def prep_data(bfile, raw_pheno, covar, outdir, prefix):
    fam_file = f"{bfile}.fam"
    if not os.path.exists(fam_file):
        sys.exit(f"错误: 找不到 {fam_file} 文件")
        
    # 1. 提取 PLINK 中的绝对顺序 (使用 IID)
    sample_order = []
    with open(fam_file) as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                sample_order.append(parts[1])
                
    # 2. 将用户的原始表型文件读入字典
    pheno_dict = {}
    num_phenos = 0
    with open(raw_pheno) as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                iid = parts[0]
                vals = parts[1:]
                pheno_dict[iid] = vals
                if len(vals) > num_phenos: num_phenos = len(vals)
                
    # 3. 输出对齐的表型文件
    aligned_pheno_path = os.path.join(outdir, f"{prefix}_aligned_pheno.txt")
    with open(aligned_pheno_path, 'w') as f:
        for iid in sample_order:
            vals = pheno_dict.get(iid, ["NA"] * num_phenos)
            f.write("\t".join(vals) + "\n")
            
    # 4. 检查并修正协变量文件 (强行添加截距 1)
    aligned_covar_path = os.path.join(outdir, f"{prefix}_aligned_covar.txt")
    with open(covar) as fin, open(aligned_covar_path, 'w') as fout:
        for line in fin:
            parts = line.strip().split()
            if not parts: continue
            if parts[0] != "1" and parts[0] != "1.0":
                fout.write("1 " + " ".join(parts) + "\n")
            else:
                fout.write(" ".join(parts) + "\n")
                
    return aligned_pheno_path, aligned_covar_path, num_phenos

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    software_paths = load_software_config(CONF_FILE)
    
    gemma_exe = software_paths.get('gemma', 'gemma')
    rscript_exe = software_paths.get('Rscript', 'Rscript')

    # 调用清洗函数
    safe_pheno, safe_covar, num_phenos = prep_data(args.bfile, args.raw_pheno, args.covar, args.outdir, args.prefix)

    cmds = []
    
    # 步骤 1: 计算全局 K 矩阵 (修正：传入对齐后的表型文件进行样本过滤)
    k_matrix_prefix = f"{args.prefix}_global"
    k_matrix_file = os.path.join(args.outdir, f"{k_matrix_prefix}.sXX.txt")
    cmds.append({
        "desc": f"Step 1: 计算 K-matrix (包含表型样本过滤)",
        "cmd": [gemma_exe, "-bfile", args.bfile, "-p", safe_pheno, "-gk", "2", "-outdir", args.outdir, "-o", k_matrix_prefix]
    })

    # 步骤 2: 多表型循环关联分析
    for i in range(1, num_phenos + 1):
        p_prefix = f"{args.prefix}_p{i}"
        raw_assoc = os.path.join(args.outdir, f"{p_prefix}.assoc.txt")
        clean_assoc = os.path.join(args.outdir, f"{p_prefix}_for_plot.txt")
        plot_prefix = os.path.join(args.outdir, p_prefix)

        cmds.append({
            "desc": f"任务 [表型 {i}]: 运行 LMM 关联分析",
            "cmd": [gemma_exe, "-bfile", args.bfile, "-p", safe_pheno, "-n", str(i), "-k", k_matrix_file, "-c", safe_covar, "-lmm", "1", "-outdir", args.outdir, "-o", p_prefix]
        })

        awk_cmd = f"awk 'BEGIN{{OFS=\"\\t\"}} NR==1 {{for(c=1;c<=NF;c++) if($c==\"p_wald\" || $c==\"p_lrt\" || $c==\"p_score\") p=c; print \"CHR\", \"SNP\", \"BP\", \"P\"}} NR>1 {{if(p!=\"\" && $p!=\"NA\") print $1, $2, $3, $p}}' {raw_assoc} > {clean_assoc}"
        cmds.append({"desc": f"任务 [表型 {i}]: 提取数据", "cmd": awk_cmd, "is_shell": True})

        plot_cmd = f"SITES=$(wc -l < {args.bfile}.bim) && {rscript_exe} {args.plot_script} {clean_assoc} $SITES {plot_prefix}"
        cmds.append({"desc": f"任务 [表型 {i}]: 绘图", "cmd": plot_cmd, "is_shell": True})

    # 执行逻辑
    if args.run == 0:
        with open(args.bash_script, 'w') as f:
            f.write("#!/bin/bash\nset -e\n\n")
            for step in cmds:
                f.write(f"echo \"=> {step['desc']}\"\n")
                if step.get("is_shell"): f.write(step['cmd'] + "\n\n")
                else: f.write(" ".join([f'"{p}"' if " " in p else p for p in step['cmd']]) + "\n\n")
        os.chmod(args.bash_script, 0o755)
        print(f"✅ 脚本已生成: {args.bash_script}")
    else:
        for step in cmds:
            print(f"\n=> {step['desc']}")
            if step.get("is_shell"): subprocess.run(step['cmd'], shell=True, check=True)
            else: subprocess.run(step['cmd'], check=True)
        print(f"\n✅ 分析完成！")

if __name__ == '__main__':
    main()

