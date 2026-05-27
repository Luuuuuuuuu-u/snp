#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
from glob import glob

def parse_args():
    parser = argparse.ArgumentParser(description='BWA-MEM 序列比对')
    parser.add_argument('-i', '--input_dir', required=True, help='输入文件目录 (通常为 fastp 质控后的输出目录)')
    parser.add_argument('-o', '--output_dir', required=True, help='输出文件目录 (SAM文件存放地)')
    parser.add_argument('-s', '--sample_file', required=True, help='样本列表文件')
    parser.add_argument('-r', '--reference', required=True, help='参考基因组 FASTA 文件路径 (需已建立 bwa 索引)')
    parser.add_argument('-p', '--paired', action='store_true', help='双端测序模式')
    
    # BWA 特有可调参数
    parser.add_argument('-t', '--threads', type=int, default=8, help='使用的 CPU 线程数 (默认: 8)')
    parser.add_argument('--rg_pl', type=str, default='ILLUMINA', help='测序平台名称，用于构建 Read Group (默认: ILLUMINA)')
    
    # 流程控制参数
    parser.add_argument('--run', type=int, choices=[0,1], default=1,
                        help='执行模式: 0=仅生成脚本, 1=直接执行(默认)')
    parser.add_argument('-b', '--bash_script', default='run_bwa.sh',
                        help='Bash脚本名称(仅在run=0时有效)')
    return parser.parse_args()

def find_fastq_files(sample, input_dir, paired):
    """查找样本对应的fastq文件（复用质控脚本的稳健查找逻辑）"""
    # 单端模式
    if not paired:
        patterns = [f"{sample}.f*q.gz", f"{sample}_1.f*q.gz"]
        for pattern in patterns:
            files = glob(os.path.join(input_dir, pattern))
            if files:
                return sorted(files)[0], None
        raise FileNotFoundError(f"未找到样本 {sample} 的单端输入文件")

    # 双端模式
    r1_patterns = [
        f"{sample}_R1*.f*q.gz",
        f"{sample}_1*.f*q.gz",
        f"{sample}.R1*.f*q.gz"
    ]

    for pattern in r1_patterns:
        r1_files = glob(os.path.join(input_dir, pattern))
        if r1_files:
            r1 = sorted(r1_files)[0]
            r2_candidates = [
                r1.replace("_R1", "_R2"),
                r1.replace("_1.", "_2."),
                r1.replace(".R1.", ".R2.")
            ]
            r2_candidates = [f for f in r2_candidates if f != r1]

            for candidate in r2_candidates:
                if os.path.exists(candidate):
                    return r1, candidate

            # 如果基于全名替换失败，尝试基于样本名前缀查找
            base_name = os.path.basename(r1)
            sample_base = base_name.split("_R1")[0].split("_1")[0].split(".R1")[0]
            r2_patterns = [f"{sample_base}_R2*.f*q.gz", f"{sample_base}_2*.f*q.gz"]
            for r2_pattern in r2_patterns:
                r2_files = glob(os.path.join(input_dir, r2_pattern))
                if r2_files:
                    return r1, sorted(r2_files)[0]
            raise FileNotFoundError(f"未找到配对文件：{r1}")

    raise FileNotFoundError(f"未找到样本 {sample} 的输入文件")

def build_bwa_command(sample, r1, r2, args):
    """构建 bwa mem 命令"""
    # 构建 Read Group 字符串 (这对下游 GATK Call SNP 极其重要)
    # 格式例如: @RG\tID:sample1\tSM:sample1\tPL:ILLUMINA
    read_group = f"@RG\\tID:{sample}\\tSM:{sample}\\tPL:{args.rg_pl}"
    
    # 基础命令: bwa mem -t 线程 -M -R ReadGroup 参考基因组
    # -M 参数用于标记较短的分裂比对为次优，兼容 GATK/Picard
    cmd = [
        "bwa", "mem",
        "-t", str(args.threads),
        "-M", 
        "-R", read_group,
        args.reference,
        r1
    ]
    
    # 如果是双端测序，加入 R2
    if args.paired and r2:
        cmd.append(r2)
        
    return cmd

def generate_shell_script(args, samples):
    """生成可执行的Shell脚本"""
    script_path = args.bash_script
    script_dir = os.path.dirname(script_path) or '.'
    os.makedirs(script_dir, exist_ok=True)

    with open(script_path, 'w') as f:
        f.write("#!/bin/bash\n")
        f.write("# 自动生成的 BWA 比对脚本\n\n")

        for sample in samples:
            try:
                r1, r2 = find_fastq_files(sample, args.input_dir, args.paired)
                cmd = build_bwa_command(sample, r1, r2, args)
                out_sam = os.path.join(args.output_dir, f"{sample}.sam")

                # 处理命令字符串，确保包含制表符的 Read Group 被引号正确包裹
                cmd_str_parts = []
                for part in cmd:
                    if "\\t" in part or " " in part:
                        cmd_str_parts.append(f"'{part}'")
                    else:
                        cmd_str_parts.append(part)
                
                # 拼接标准输出重定向 (> sample.sam)
                cmd_str = " ".join(cmd_str_parts) + f" > {out_sam}"
                f.write(cmd_str + "\n")
                
                print(f"已为样本 {sample} 生成命令")
            except Exception as e:
                print(f"处理样本 {sample} 时出错: {str(e)}", file=sys.stderr)

    os.chmod(script_path, 0o755)
    print(f"\n已生成可执行脚本: {script_path}")
    print(f"请使用以下命令运行: bash {script_path}")

def execute_bwa_commands(args, samples):
    """直接执行 bwa 命令"""
    for sample in samples:
        try:
            r1, r2 = find_fastq_files(sample, args.input_dir, args.paired)
            cmd = build_bwa_command(sample, r1, r2, args)
            out_sam = os.path.join(args.output_dir, f"{sample}.sam")

            print(f"\n正在比对样本: {sample}")
            print(f"执行命令: {' '.join(cmd)} > {out_sam}")

            # 执行 bwa 并将 stdout 重定向到 SAM 文件
            with open(out_sam, 'w') as f_out:
                subprocess.run(cmd, stdout=f_out, check=True)
                
            print(f"样本 {sample} 比对完成，已生成: {out_sam}")
        except subprocess.CalledProcessError as e:
            print(f"命令执行失败: {e.cmd}", file=sys.stderr)
            print(f"返回码: {e.returncode}", file=sys.stderr)
        except Exception as e:
            print(f"处理样本 {sample} 时出错: {str(e)}", file=sys.stderr)

def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    with open(args.sample_file) as f:
        samples = [s.strip() for s in f if s.strip()]

    if args.run == 0:
        generate_shell_script(args, samples)
    else:
        execute_bwa_commands(args, samples)

if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        print("\n程序被用户中断", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"\n程序运行出错: {str(e)}", file=sys.stderr)
        sys.exit(1)

