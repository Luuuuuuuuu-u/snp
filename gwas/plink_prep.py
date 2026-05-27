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
    parser = argparse.ArgumentParser(description='GWAS 预处理: VCF转PLINK -> 双引擎PCA (带 Tracy-Widom 智能检验 & NA 防御)')

    parser.add_argument('-i', '--input_vcf', required=True, help='输入的高质量 VCF 文件 (.vcf.gz)')
    parser.add_argument('-o', '--out_prefix', required=True, help='输出文件前缀 (例: ./gwas_out/my_cohort)')
    parser.add_argument('-chr', '--chr_set', type=int, default=26, help='物种染色体数')

    parser.add_argument('--pca_method', choices=['plink', 'eigensoft'], default='plink', help='计算 PCA 的引擎')
    parser.add_argument('--maf', type=float, default=0.05, help='计算 PCA 时的次等位基因频率阈值')
    
    parser.add_argument('--pca_num', type=str, default='3', 
                        help='提取前几个主成分。设为 "auto" 时开启智能检测 (仅 EIGENSOFT 支持基于 P 值的智能提取)')

    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='0=生成脚本, 1=直接执行')
    parser.add_argument('-b', '--bash_script', default='run_plink_prep.sh', help='生成的Bash脚本名')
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
    out_dir = os.path.dirname(os.path.abspath(args.out_prefix))
    os.makedirs(out_dir, exist_ok=True)
    software_paths = load_software_config(CONF_FILE)

    plink_exe = software_paths.get('plink', 'plink')
    smartpca_exe = software_paths.get('smartpca', 'smartpca')
    convertf_exe = software_paths.get('convertf', 'convertf')

    bed_prefix = args.out_prefix
    pca_prefix = f"{args.out_prefix}_pca"
    covar_file = f"{args.out_prefix}_covariates.txt"

    # ================= 解析 auto 参数 =================
    is_auto = args.pca_num.lower() == 'auto'
    pca_num_val = 3
    if not is_auto:
        try:
            pca_num_val = int(args.pca_num)
        except ValueError:
            sys.exit("Error: --pca_num 参数必须是整数 (如 3, 5) 或者 'auto'！")

    cmds = []

    # Step 1 & 2: VCF 转 PLINK 并修正 ID
    cmds.append({"desc": "Step 1: VCF 转换为 PLINK 二进制格式", 
                 "cmd": [plink_exe, "--vcf", args.input_vcf, "--make-bed", "--out", bed_prefix, "--chr-set", str(args.chr_set), "--allow-extra-chr"]})
    
    awk_cmd = f"awk '{{$2=$1\":\"$4; print $0}}' {bed_prefix}.bim > {bed_prefix}.tmp.bim && mv {bed_prefix}.tmp.bim {bed_prefix}.bim"
    cmds.append({"desc": "Step 2: 规范化 SNP ID", "cmd": awk_cmd, "is_shell": True})

    # ================= 分支逻辑：PCA 引擎 =================
    if args.pca_method == 'plink':
        if is_auto:
            print("Warning: PLINK 引擎不支持 'auto' 模式。已自动将提取数量回退为默认值 3。")
            pca_num_val = 3
            
        cmds.append({"desc": f"Step 3 (PLINK): 计算 PCA", 
                     "cmd": [plink_exe, "--bfile", bed_prefix, "--pca", str(pca_num_val), "--maf", str(args.maf), "--out", pca_prefix, "--chr-set", str(args.chr_set), "--allow-extra-chr"]})

        awk_print_cols = ", ".join([f"${i}" for i in range(3, 3 + pca_num_val)])
        extract_cmd = f"awk '{{print {awk_print_cols}}}' {pca_prefix}.eigenvec > {covar_file}"
        cmds.append({"desc": f"Step 4 (PLINK): 提取前 {pca_num_val} 个主成分", "cmd": extract_cmd, "is_shell": True})

    elif args.pca_method == 'eigensoft':
        par_convert = f"{bed_prefix}_convertf.par"
        with open(par_convert, 'w') as f:
            f.write(f"genotypename:    {bed_prefix}.bed\n")
            f.write(f"snpname:         {bed_prefix}.bim\n")
            f.write(f"indivname:       {bed_prefix}.fam\n")
            f.write(f"outputformat:    EIGENSTRAT\n")
            f.write(f"genotypeoutname: {bed_prefix}.geno\n")
            f.write(f"snpoutname:      {bed_prefix}.snp\n")
            f.write(f"indivoutname:    {bed_prefix}.ind\n")
        
        cmds.append({"desc": "Step 3a (EIGENSOFT): 格式转换为 EIGENSTRAT", "cmd": [convertf_exe, "-p", par_convert]})

        par_pca = f"{bed_prefix}_smartpca.par"
        evec_out = f"{pca_prefix}.evec"
        eval_out = f"{pca_prefix}.eval"
        smartpca_log = f"{pca_prefix}_smartpca.log"
        
        calc_pcs = 10 if is_auto else pca_num_val 
        
        with open(par_pca, 'w') as f:
            f.write(f"genotypename: {bed_prefix}.geno\n")
            f.write(f"snpname:      {bed_prefix}.snp\n")
            f.write(f"indivname:    {bed_prefix}.ind\n")
            f.write(f"evecoutname:  {evec_out}\n")
            f.write(f"evaloutname:  {eval_out}\n")
            f.write(f"numoutevec:   {calc_pcs}\n")
            f.write(f"numoutlieriter: 0\n") 
            f.write(f"altnormstyle: NO\n")

        cmds.append({
            "desc": "Step 3b (EIGENSOFT): 运行 smartpca 并输出日志以备 Tracy-Widom 检验",
            "cmd": f"{smartpca_exe} -p {par_pca} > {smartpca_log}",
            "is_shell": True
        })

        if is_auto:
            # 修改点 1：awk 引擎只负责客观统计真实数量，不再包揽防呆逻辑 (去掉最后的 ?c:3)
            tw_parser_awk = "awk 'BEGIN{c=0} /Tracy-Widom/,0 {if (NF>=5 && $1~/^[0-9]+$/) {if ($5 != \"NA\" && $5+0 < 0.05) c++}} END{print c}'"
            
            # 修改点 2：在 Shell 层面加入具有人机交互视角的 if-else 判定与真实情况输出
            extract_cmd = (
                f"ACTUAL_PC=$({tw_parser_awk} {smartpca_log}) && "
                f"if [ \"$ACTUAL_PC\" -eq 0 ]; then "
                f"  echo \"=> [Warning] 智能检验未发现任何显著的PC (P均>0.05或全为NA)！为防止下游报错，保护机制已强制提取前 3 个。\"; "
                f"  AUTO_PC=3; "
                f"else "
                f"  echo \"=> [Info] Tracy-Widom 智能检验完毕：真实检测到 $ACTUAL_PC 个极其显著的主成分 (P<0.05，已过滤 NA)。\"; "
                f"  AUTO_PC=$ACTUAL_PC; "
                f"fi && "
                f"sed '1d' {evec_out} | awk -v n=$AUTO_PC '{{printf \"%s\", $2; for(i=3;i<=n+1;i++) printf \"\\t\"$i; print \"\"}}' > {covar_file}"
            )
            cmds.append({
                "desc": "Step 4 (EIGENSOFT - AUTO 模式): 诚实解析日志并提取主成分",
                "cmd": extract_cmd, "is_shell": True
            })
        else:
            awk_print_cols = ", ".join([f"${i}" for i in range(2, 2 + pca_num_val)])
            extract_cmd = f"sed '1d' {evec_out} | awk '{{print {awk_print_cols}}}' > {covar_file}"
            cmds.append({
                "desc": f"Step 4 (EIGENSOFT): 强行提取指定的 {pca_num_val} 个主成分",
                "cmd": extract_cmd, "is_shell": True
            })

    # ==========================================================

    if args.run == 0:
        with open(args.bash_script, 'w') as f:
            f.write("#!/bin/bash\nset -e\n\n")
            for step in cmds:
                f.write(f"echo \"=> {step['desc']}\"\n")
                if step.get("is_shell"): f.write(step['cmd'] + "\n\n")
                else: f.write(" ".join([f'"{p}"' if " " in p else p for p in step['cmd']]) + "\n\n")
        os.chmod(args.bash_script, 0o755)
        print(f"完成！已生成自动化脚本: {args.bash_script}")
    else:
        for step in cmds:
            print(f"\n=> {step['desc']}")
            if step.get("is_shell"): subprocess.run(step['cmd'], shell=True, check=True)
            else: subprocess.run(step['cmd'], check=True)
        print(f"\n预处理全部完成！协变量文件位于: {covar_file}")

if __name__ == '__main__':
    main()

