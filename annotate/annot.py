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
    parser = argparse.ArgumentParser(description='现代化变异注释: VCF瘦身 -> table_annovar 直出宽表')

    parser.add_argument('-i', '--input_vcf', required=True, help='输入的原始 VCF 文件 (如 test.40k.vcf.gz)')
    parser.add_argument('-o', '--outdir', required=True, help='输出目录')
    parser.add_argument('-prefix', '--prefix', default='snp_annot', help='输出文件前缀')

    # ANNOVAR 参数
    parser.add_argument('-buildver', '--buildver', required=True, help='参考基因组版本 (例如: cli, Ovis2.0)')
    parser.add_argument('-db', '--db_dir', required=True, help='ANNOVAR 数据库绝对路径')
    
    # 流程控制
    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='0=仅生成脚本, 1=直接执行')
    parser.add_argument('-sh', '--bash_script', default='run_annovar.sh', help='生成的Bash脚本名')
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

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    software_paths = load_software_config(CONF_FILE)

    bcftools_exe = software_paths.get('bcftools', 'bcftools')
    perl_exe = software_paths.get('perl', 'perl')
    table_annovar = software_paths.get('table_annovar.pl', 'table_annovar.pl')

    cmds = []
    
    clean_vcf = os.path.join(args.outdir, f"{args.prefix}_sites_only.vcf")
    anno_out_prefix = os.path.join(args.outdir, args.prefix)
    final_table = f"{anno_out_prefix}.{args.buildver}_multianno.txt"
    clean_table = f"{anno_out_prefix}_Clean_Annotation.txt"

    # ==================== Step 1: VCF 极度瘦身 (Sites-only) ====================
    # 逻辑：去除 INFO, 去除 FORMAT, 去除所有样本基因型(-G)，仅保留位点坐标
    cmd_slim = f"{bcftools_exe} annotate -x INFO,FORMAT {args.input_vcf} | {bcftools_exe} view -G > {clean_vcf}"
    cmds.append({
        "desc": "Step 1: VCF 极度瘦身 (剥离基因型，生成 Sites-only VCF 极大提速注释)",
        "cmd": cmd_slim, "is_shell": True
    })

    # ==================== Step 2: 现代化 Table Annovar 核心注释 ====================
    # 逻辑：直接读取 VCF，输出人类可读的大宽表
    cmd_annot = [
        perl_exe, table_annovar,
        clean_vcf, args.db_dir,
        "-buildver", args.buildver,
        "-out", anno_out_prefix,
        "-remove",               # 自动清理中间垃圾文件
        "-protocol", "refGene",  # 使用基因结构库
        "-operation", "g",       # g = gene-based 注释
        "-nastring", ".",        # 空白数据用 . 填充
        "-vcfinput"              # 告诉软件输入的是 VCF
    ]
    cmds.append({"desc": "Step 2: 执行 table_annovar 生成全基因组注释宽表", "cmd": cmd_annot})

    # ==================== Step 3: 表头清洗与列提取 (准备对接 GWAS) ====================
    # 逻辑：ANNOVAR默认表头是 Chr 和 Start。这里用 awk 删除冗余的 End 列，并将 Chr/Start 标准化为 CHR/BP，方便下游合并。
    cmd_clean = (
        f"awk 'BEGIN{{OFS=\"\\t\"}} "
        f"NR==1{{$1=\"CHR\"; $2=\"BP\"; print $1,$2,$4,$5,$6,$7,$8,$9,$10}} "
        f"NR>1{{print $1,$2,$4,$5,$6,$7,$8,$9,$10}}' {final_table} > {clean_table}"
    )
    cmds.append({
        "desc": "Step 3: 数据清洗 (统一表头为 CHR 和 BP，剔除冗余列，为 GWAS 结果合并铺平道路)",
        "cmd": cmd_clean, "is_shell": True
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
        print(f"\n注释流完成！完美清洗后的注释表位于: {clean_table}")

if __name__ == '__main__':
    main()

