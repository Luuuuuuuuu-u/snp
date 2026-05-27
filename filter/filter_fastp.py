#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
from glob import glob

def parse_args():
    parser = argparse.ArgumentParser(description='FASTQ质控过滤')
    parser.add_argument('-i', '--input_dir', required=True, help='输入文件目录')
    parser.add_argument('-o', '--output_dir', required=True, help='输出文件目录')
    parser.add_argument('-s', '--sample_file', required=True, help='样本列表文件')
    parser.add_argument('-p', '--paired', action='store_true', help='双端测序模式')
    parser.add_argument('-l', '--length', type=int, default=30, help='最小读长要求')
    parser.add_argument('-n', '--n_base', type=float, default=5, help='最大N碱基数目')
    parser.add_argument('-q', '--quality', type=int, default=20, help='最低质量值')
    # 新增 -u 参数
    parser.add_argument('-u', '--unqualified_percent_limit', type=int, default=40, 
                        help='允许的不合格碱基的最大百分比 (0~100)。默认 40 表示 40%')
    parser.add_argument('--run', type=int, choices=[0,1], default=1,
                      help='执行模式: 0=仅生成脚本, 1=直接执行(默认)')
    parser.add_argument('-b', '--bash_script', default='run_fastp.sh',
                      help='Bash脚本名称(仅在run=0时有效)')
    return parser.parse_args()

def find_fastq_files(sample, input_dir, paired):
    """查找样本对应的fastq文件（区分单端/双端模式）"""
    # 单端模式：直接匹配样本名的文件
    if not paired:
        patterns = [
            f"{sample}.f*q.gz"
        ]
        for pattern in patterns:
            files = glob(os.path.join(input_dir, pattern))
            if files:
                # 取字典序第一个匹配的文件
                return sorted(files)[0], None

        raise FileNotFoundError(f"未找到样本 {sample} 的单端输入文件")

    # 双端模式：匹配R1和R2文件
    r1_patterns = [
        f"{sample}_R1*.f*q.gz",
        f"{sample}_1*.f*q.gz",
        f"{sample}.R1*.f*q.gz"
    ]

    for pattern in r1_patterns:
        r1_files = glob(os.path.join(input_dir, pattern))
        if r1_files:
            r1 = sorted(r1_files)[0]
            # 尝试可能的R2文件名模式
            r2_candidates = [
                r1.replace("_R1.fq", "_R2.fq"),
                r1.replace("_1.fq", "_2.fq"),
                r1.replace(".R1.fq", ".R2.fq")
            ]

            r2_candidates = [f for f in r2_candidates if f != r1]

            # 检查每个候选文件是否存在
            for candidate in r2_candidates:
                if os.path.exists(candidate):
                    return r1, candidate

            # 如果所有候选都不存在，尝试基于样本名查找
            base_name = os.path.basename(r1)
            sample_base = base_name.split("_R1")[0].split("_1")[0].split(".R1")[0]
            r2_patterns = [
                f"{sample_base}_R2*.f*q.gz",
                f"{sample_base}_2*.f*q.gz",
                f"{sample_base}.R2*.f*q.gz"
            ]

            for r2_pattern in r2_patterns:
                r2_files = glob(os.path.join(input_dir, r2_pattern))
                if r2_files:
                    return r1, sorted(r2_files)[0]

            raise FileNotFoundError(f"未找到配对文件：{r1}")

    # 如果所有模式都失败，尝试直接基于样本名查找
    patterns = [
        f"{sample}_*.f*q.gz",
        f"{sample}.*.f*q.gz"
    ]
    for pattern in patterns:
        files = glob(os.path.join(input_dir, pattern))
        if len(files) >= 2:
            # 尝试区分R1和R2
            r1_candidates = [f for f in files if "_R1" in f or "_1" in f or ".R1" in f]
            r2_candidates = [f for f in files if "_R2" in f or "_2" in f or ".R2" in f]

            if r1_candidates and r2_candidates:
                return sorted(r1_candidates)[0], sorted(r2_candidates)[0]

    raise FileNotFoundError(f"未找到样本 {sample} 的输入文件")

def build_fastp_command(sample, r1, r2, args):
    """构建fastp命令（确保所有参数顺序正确）"""
    # 基础命令部分 (新增了 --unqualified_percent_limit 参数)
    cmd = [
        "fastp",
        "--length_required", str(args.length),
        "--n_base_limit", str(int(args.n_base)),
        "--qualified_quality_phred", str(args.quality),
        "--unqualified_percent_limit", str(args.unqualified_percent_limit),
        "-i", r1
    ]

    # 输出文件
    if args.paired and r2:
        cmd += [
            "-I", r2,
            "-o", os.path.join(args.output_dir, f'{sample}_1.fq.gz'),
            "-O", os.path.join(args.output_dir, f'{sample}_2.fq.gz')
        ]
    else:
        # 单端模式
        cmd += [
            "-o", os.path.join(args.output_dir, f'{sample}.fq.gz')
        ]

    # 报告文件
    cmd += [
        "-j", os.path.join(args.output_dir, f'{sample}.json'),
        "-h", os.path.join(args.output_dir, f'{sample}.html')
    ]

    return cmd

def generate_shell_script(args, samples):
    """生成可执行的Shell脚本"""
    # 直接使用用户指定的脚本名称
    script_path = args.bash_script

    # 确保脚本目录存在
    script_dir = os.path.dirname(script_path) or '.'
    os.makedirs(script_dir, exist_ok=True)

    with open(script_path, 'w') as f:
        f.write("#!/bin/bash\n")
        f.write(f"# 自动生成的fastp脚本\n")

        for sample in samples:
            try:
                r1, r2 = find_fastq_files(sample, args.input_dir, args.paired)
                cmd = build_fastp_command(sample, r1, r2, args)

                # 将命令列表转换为可执行的字符串
                cmd_str = " ".join(cmd)
                f.write(cmd_str + "\n")
                print(f"已为样本 {sample} 生成命令")
            except Exception as e:
                print(f"处理样本 {sample} 时出错: {str(e)}", file=sys.stderr)

    os.chmod(script_path, 0o755)
    print(f"\n已生成可执行脚本: {script_path}")
    print(f"请使用以下命令运行: bash {script_path}")

def execute_fastp_commands(args, samples):
    """直接执行fastp命令"""
    for sample in samples:
        try:
            r1, r2 = find_fastq_files(sample, args.input_dir, args.paired)
            cmd = build_fastp_command(sample, r1, r2, args)

            print(f"\n正在处理样本: {sample}")
            print("执行命令: " + " ".join(cmd))

            # 使用列表形式执行命令
            subprocess.run(cmd, check=True)
            print(f"样本 {sample} 处理完成")
        except subprocess.CalledProcessError as e:
            print(f"命令执行失败: {e.cmd}", file=sys.stderr)
            print(f"返回码: {e.returncode}", file=sys.stderr)
        except Exception as e:
            print(f"处理样本 {sample} 时出错: {str(e)}", file=sys.stderr)

def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    # 读取样本列表
    with open(args.sample_file) as f:
        samples = [s.strip() for s in f if s.strip()]

    if args.run == 0:
        generate_shell_script(args, samples)
    else:
        execute_fastp_commands(args, samples)

if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        print("\n程序被用户中断", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"\n程序运行出错: {str(e)}", file=sys.stderr)
        sys.exit(1)

