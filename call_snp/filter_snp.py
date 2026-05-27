#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys

CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"

def parse_args():
    parser = argparse.ArgumentParser(description='GATK + BCFtools: 高可信度 SNP 严苛过滤 (支持自动剔除游离片段及染色体换皮)')
    parser.add_argument('-i', '--input_vcf', required=True, help='输入的原始群体 VCF (.vcf.gz)')
    parser.add_argument('-R', '--reference', required=True, help='参考基因组 .fasta')
    parser.add_argument('-o', '--out_prefix', required=True, help='输出文件前缀 (例: ./results/strict_snp)')
    parser.add_argument('-m', '--memory', type=str, default="8G", help='Java 内存 (默认 8G)')

    # ������ 染色体名称替换映射文件
    parser.add_argument('--rename_chrs', type=str, help='染色体名称映射文件 (如 chr_rename.txt)。若提供，将自动剔除未在列表中的片段，并重命名主染色体')

    # 动态阈值参数
    parser.add_argument('--qual', type=float, default=30.0, help='最低 Read 质量 (默认: 30.0)')
    parser.add_argument('--qd', type=float, default=2.0, help='质量深度比 QD (默认: 2.0)')
    parser.add_argument('--sor', type=float, default=3.0, help='链偏好性 SOR (默认: 3.0)')
    parser.add_argument('--fs', type=float, default=60.0, help='Fisher链偏好性 FS (默认: 60.0)')
    parser.add_argument('--mq', type=float, default=40.0, help='比对质量 MQ (默认: 40.0)')
    parser.add_argument('--mq_rank_sum', type=float, default=-12.5, help='比对质量秩和检验 (默认: -12.5)')
    parser.add_argument('--read_pos', type=float, default=-8.0, help='位置偏好秩和检验 (默认: -8.0)')

    parser.add_argument('--max_missing', type=float, default=0.1, help='最大缺失率 (默认: 0.1)')
    parser.add_argument('--mac', type=int, default=2, help='最小次等位基因计数 MAC (默认: 2)')

    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='0=生成脚本, 1=直接执行')
    parser.add_argument('-b', '--bash_script', default='run_strict_filter.sh', help='生成的Bash脚本名')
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
    os.makedirs(os.path.dirname(os.path.abspath(args.out_prefix)), exist_ok=True)
    software_paths = load_software_config(CONF_FILE)

    gatk_exe = software_paths.get('gatk', 'gatk')
    bcftools_exe = software_paths.get('bcftools', 'bcftools')

    # =========================================================
    # ������ 新增逻辑：如果提供了映射文件，提前解析出需要保留的“原名”
    # =========================================================
    target_chr_str = None
    if args.rename_chrs:
        old_names = []
        try:
            with open(args.rename_chrs, 'r') as f:
                for line in f:
                    line = line.strip()
                    # 跳过空行和注释行
                    if not line or line.startswith('#'): continue
                    parts = line.split()
                    if len(parts) >= 1:
                        old_names.append(parts[0]) # 提取第一列（如 NC_037328.1）
        except Exception as e:
            print(f"❌ 读取染色体映射文件失败: {e}")
            sys.exit(1)
        
        if not old_names:
            print(f"❌ 染色体映射文件 {args.rename_chrs} 内容为空或格式不正确！")
            sys.exit(1)
            
        # 将列表拼成以逗号分隔的字符串，喂给 bcftools 的 -t 参数
        target_chr_str = ",".join(old_names)


    # 定义各个步骤的中间文件
    raw_snp = f"{args.out_prefix}.step1.raw_snp.vcf.gz"
    tagged_snp = f"{args.out_prefix}.step2.tagged_snp.vcf.gz"
    qc_snp = f"{args.out_prefix}.step3.qc_clean.vcf.gz"

    cmds = []

    cmds.append({
        "desc": "Step 1: 提取原始 SNP",
        "cmd": [gatk_exe, "--java-options", f"-Xmx{args.memory}", "SelectVariants",
                "-R", args.reference, "-V", args.input_vcf, "-select-type", "SNP", "-O", raw_snp]
    })

    filter_args = [
        "-filter", f"QUAL < {args.qual}", "--filter-name", "LowQUAL",
        "-filter", f"QD < {args.qd}", "--filter-name", "LowQD",
        "-filter", f"FS > {args.fs}", "--filter-name", "HighFS",
        "-filter", f"MQ < {args.mq}", "--filter-name", "LowMQ",
        "-filter", f"SOR > {args.sor}", "--filter-name", "HighSOR",
        "-filter", f"MQRankSum < {args.mq_rank_sum}", "--filter-name", "LowMQRankSum",
        "-filter", f"ReadPosRankSum < {args.read_pos}", "--filter-name", "LowReadPosRankSum"
    ]

    cmds.append({
        "desc": "Step 2: GATK 独立条件精细化诊断打标",
        "cmd": [gatk_exe, "--java-options", f"-Xmx{args.memory}", "VariantFiltration",
                "-R", args.reference, "-V", raw_snp] + filter_args + ["-O", tagged_snp]
    })

    # =========================================================
    # ������ 修改 Step 3: 把 `-t` (靶向提取) 和常规质控合并，极大提升速度
    # =========================================================
    step3_cmd = [bcftools_exe, "view", "-m2", "-M2", "-v", "snps", "-f", "PASS",
                 "-i", f"F_MISSING<={args.max_missing} && MAC>{args.mac}"]
    
    # 如果解析出了需要保留的染色体，在这里直接拦截！
    if target_chr_str:
        step3_cmd.extend(["-t", target_chr_str])
        desc_3 = f"Step 3: BCFtools 质控并剔除游离片段 (保留目标染色体, Missing<={args.max_missing}, MAC>{args.mac})"
    else:
        desc_3 = f"Step 3: BCFtools 群体质控 (Biallelic, Missing<={args.max_missing}, MAC>{args.mac})"

    step3_cmd.extend(["-O", "z", "-o", qc_snp, tagged_snp])

    cmds.append({
        "desc": desc_3,
        "cmd": step3_cmd
    })

    # =========================================================
    # Step 4: 此时数据已经只剩下目标染色体了，再安全地进行改名
    # =========================================================
    final_snp = qc_snp # 默认情况下，最终文件就是质控后的文件

    if args.rename_chrs:
        final_snp = f"{args.out_prefix}.step4.final_renamed.vcf.gz"
        cmds.append({
            "desc": f"Step 4: 染色体名称重命名 (基于 {args.rename_chrs})",
            "cmd": [bcftools_exe, "annotate", "--rename-chrs", args.rename_chrs,
                    "-O", "z", "-o", final_snp, qc_snp]
        })

    # 最后的索引步骤始终针对最终文件进行
    cmds.append({
        "desc": "最终步: 为高质量 VCF 建立 tabix 索引",
        "cmd": [bcftools_exe, "index", "-t", final_snp]
    })

    if args.run == 0:
        with open(args.bash_script, 'w') as f:
            f.write("#!/bin/bash\nset -e\n\n")
            for step in cmds:
                f.write(f"echo \"=> {step['desc']}\"\n")
                f.write(" ".join([f'"{p}"' if " " in p else p for p in step['cmd']]) + "\n\n")
            f.write(f"echo \"✅ 过滤全部完成！最终可用于 GWAS 的纯净数据位于: {final_snp}\"\n")
        os.chmod(args.bash_script, 0o755)
        print(f"✅ 已生成支持换皮与剔除片段的过滤脚本: {args.bash_script}")
    else:
        for step in cmds:
            print(f"\n=> {step['desc']}")
            subprocess.run(step['cmd'], check=True)
        print(f"\n✅ 过滤全部完成！最终可用于 GWAS 的纯净数据位于: {final_snp}")

if __name__ == '__main__':
    main()
