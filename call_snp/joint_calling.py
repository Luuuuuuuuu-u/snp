#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
import shutil

# ==============================================================================
# 全局配置文件路径 (V1.0 流水线统一配置)
CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"
# ==============================================================================

def parse_args():
    parser = argparse.ArgumentParser(description='GATK: 联合呼叫 (极简直通版) + 分离 SNP/INDEL + 标准化输出参数')
    
    # 输入相关
    parser.add_argument('-i', '--input_dir', required=True, help='输入目录 (.g.vcf.gz 所在位置)')
    parser.add_argument('-s', '--sample_file', required=True, help='样本列表文件')
    parser.add_argument('-R', '--reference', required=True, help='参考基因组 .fasta')
    parser.add_argument('-L', '--intervals', required=True, help='运行区域，可以是单条染色体(chr1)，也可以是 target.bed')

    # ������ 核心修改：分离目录与前缀
    parser.add_argument('-o', '--outdir', required=True, help='输出的最终文件夹路径 (例如: /home/user/results/)')
    parser.add_argument('-p', '--prefix', required=True, help='输出文件前缀 (例如: my_cohort)')
    
    # 资源与流程控制
    parser.add_argument('-m', '--memory', type=str, default="16G", help='Java 内存 (建议 16G-32G)')
    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='执行模式: 0=生成脚本, 1=直接执行')
    parser.add_argument('-b', '--bash_script', default='run_joint_calling.sh', help='Bash脚本名称')
    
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

def get_v_args(sample_file, input_dir):
    """验证并提取所有样本的 GVCF 路径"""
    v_args = []
    with open(sample_file, 'r', encoding='utf-8') as f:
        for sample in f:
            sample = sample.strip()
            if not sample: continue
            gvcf_path = os.path.join(input_dir, f"{sample}.g.vcf.gz")
            if os.path.exists(gvcf_path):
                v_args.extend(["-V", gvcf_path])
            else:
                print(f"[警告] 找不到样本 {sample} 的 GVCF 文件: {gvcf_path}", file=sys.stderr)
    return v_args

def build_commands(args, v_args, software_paths):
    gatk_exe = software_paths.get('gatk', 'gatk')

    # 1. 确保输出目录是绝对路径
    out_dir = os.path.abspath(args.outdir)
    prefix = args.prefix

    # 2. ������ 统一拼接所有的绝对路径，彻底锁死扩展名
    output_vcf = os.path.join(out_dir, f"{prefix}.vcf.gz")
    snp_vcf = os.path.join(out_dir, f"{prefix}.snp.vcf.gz")
    indel_vcf = os.path.join(out_dir, f"{prefix}.indel.vcf.gz")
    
    # 将 db 和 tmp 文件夹强制锁定在 out_dir 目录下，并带上前缀防冲突
    db_path = os.path.join(out_dir, f"{prefix}_GenomicsDB")
    tmp_dir = os.path.join(out_dir, f"{prefix}_tmp")

    # [命令1] GenomicsDBImport
    import_cmd = [
        gatk_exe, "--java-options", f"-Xmx{args.memory}", "GenomicsDBImport",
        "--genomicsdb-workspace-path", db_path,
        "-L", args.intervals,
        "--tmp-dir", tmp_dir
    ] + v_args

    # [命令2] GenotypeGVCFs
    genotype_cmd = [
        gatk_exe, "--java-options", f"-Xmx{args.memory}", "GenotypeGVCFs",
        "-R", args.reference,
        "-V", f"gendb://{db_path}",
        "-O", output_vcf,
        "--tmp-dir", tmp_dir
    ]

    # [命令3] 提取纯 SNP
    snp_cmd = [
        gatk_exe, "--java-options", f"-Xmx{args.memory}", "SelectVariants",
        "-R", args.reference,
        "-V", output_vcf,
        "-select-type", "SNP",
        "-O", snp_vcf,
        "--tmp-dir", tmp_dir
    ]

    # [命令4] 提取纯 INDEL
    indel_cmd = [
        gatk_exe, "--java-options", f"-Xmx{args.memory}", "SelectVariants",
        "-R", args.reference,
        "-V", output_vcf,
        "-select-type", "INDEL",
        "-O", indel_vcf,
        "--tmp-dir", tmp_dir
    ]

    return import_cmd, genotype_cmd, snp_cmd, indel_cmd, tmp_dir, db_path, output_vcf, snp_vcf, indel_vcf

def generate_shell_script(args, v_args, software_paths):
    import_cmd, genotype_cmd, snp_cmd, indel_cmd, tmp_dir, db_path, output_vcf, snp_vcf, indel_vcf = build_commands(args, v_args, software_paths)
    script_path = args.bash_script
    os.makedirs(os.path.dirname(os.path.abspath(script_path)) or '.', exist_ok=True)

    with open(script_path, 'w', encoding='utf-8') as f:
        f.write("#!/bin/bash\nset -e\n\n")
        f.write(f"TMP_DIR=\"{tmp_dir}\"\nDB_PATH=\"{db_path}\"\n\n")

        # 安全钩子
        f.write("trap 'echo \"正在自动清理临时目录: $TMP_DIR\"; rm -rf \"$TMP_DIR\"' EXIT\n\n")

        f.write("mkdir -p \"$TMP_DIR\"\n")
        f.write("if [ -d \"$DB_PATH\" ]; then\n")
        f.write("    echo \"警告: 数据库已存在，正在删除旧库...\"\n")
        f.write("    rm -rf \"$DB_PATH\"\nfi\n\n")

        f.write("echo \"[1/4] 正在导入 GenomicsDB (如果提供了 List，GATK 将依次合并所有区域)...\"\n")
        f.write(" ".join([f'"{p}"' if " " in p else p for p in import_cmd]) + "\n\n")

        f.write("echo \"[2/4] 正在生成群体原始 VCF...\"\n")
        f.write(" ".join([f'"{p}"' if " " in p else p for p in genotype_cmd]) + "\n\n")
        
        f.write("echo \"[3/4] 正在从原始 VCF 中分离纯 SNP 集合...\"\n")
        f.write(" ".join([f'"{p}"' if " " in p else p for p in snp_cmd]) + "\n\n")

        f.write("echo \"[4/4] 正在从原始 VCF 中分离纯 INDEL 集合...\"\n")
        f.write(" ".join([f'"{p}"' if " " in p else p for p in indel_cmd]) + "\n\n")
        
        f.write(f"echo \"✅ 全部任务顺利完成！\"\n")
        f.write(f"echo \"   原始混合结果 : {output_vcf}\"\n")
        f.write(f"echo \"   纯 SNP 结果  : {snp_vcf}\"\n")
        f.write(f"echo \"   纯 INDEL 结果: {indel_vcf}\"\n")

    os.chmod(script_path, 0o755)
    print(f"\n✅ 已生成极简版批处理脚本: {script_path}")

def execute_commands_directly(args, v_args, software_paths):
    import_cmd, genotype_cmd, snp_cmd, indel_cmd, tmp_dir, db_path, output_vcf, snp_vcf, indel_vcf = build_commands(args, v_args, software_paths)

    try:
        os.makedirs(tmp_dir, exist_ok=True)
        if os.path.exists(db_path):
            shutil.rmtree(db_path)

        print(f"\n[1/4] 正在入库至 GenomicsDB: {db_path}")
        subprocess.run(import_cmd, check=True)

        print(f"\n[2/4] 正在生成群体原始 VCF: {output_vcf}")
        subprocess.run(genotype_cmd, check=True)
        
        print(f"\n[3/4] 正在提取纯 SNP 至: {snp_vcf}")
        subprocess.run(snp_cmd, check=True)

        print(f"\n[4/4] 正在提取纯 INDEL 至: {indel_vcf}")
        subprocess.run(indel_cmd, check=True)

        print(f"\n✅ 运行成功！已产出以下文件：")
        print(f"   -> {output_vcf} (原始)")
        print(f"   -> {snp_vcf} (纯SNP)")
        print(f"   -> {indel_vcf} (纯INDEL)")

    except subprocess.CalledProcessError as e:
        print(f"\n❌ GATK 运行报错，请检查终端输出。")
        sys.exit(1)
    finally:
        if os.path.exists(tmp_dir):
            shutil.rmtree(tmp_dir)

def main():
    args = parse_args()
    
    # 提前建好输出主目录
    if args.outdir:
        os.makedirs(os.path.abspath(args.outdir), exist_ok=True)

    software_paths = load_software_config(CONF_FILE)
    v_args = get_v_args(args.sample_file, args.input_dir)

    if not v_args:
        sys.exit("致命错误: 没有找到任何有效的 GVCF 文件！")

    if args.run == 0:
        generate_shell_script(args, v_args, software_paths)
    else:
        execute_commands_directly(args, v_args, software_paths)

if __name__ == '__main__':
    main()

