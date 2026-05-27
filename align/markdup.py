#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
from glob import glob

# ==============================================================================
# 全局配置文件路径 (固定指向你指定的路径)
CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"
# ==============================================================================

def parse_args():
    parser = argparse.ArgumentParser(description='GATK: 标记 BAM 文件中的 PCR 重复 (MarkDuplicates)')
    parser.add_argument('-i', '--input_dir', required=True, help='输入目录 (Sorted BAM 所在目录)')
    parser.add_argument('-o', '--output_dir', required=True, help='输出目录 (存放去重后的 BAM)')
    parser.add_argument('-s', '--sample_file', required=True, help='样本列表文件')
    
    # GATK 内存控制
    parser.add_argument('-m', '--memory', type=str, default="8G", help='分配给 GATK 的 Java 内存 (默认: 8G)')
    
    # 流程控制
    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='0=生成脚本, 1=直接执行')
    parser.add_argument('-b', '--bash_script', default='run_markdup.sh', help='生成的Bash脚本名')
    return parser.parse_args()

def load_software_config(conf_path):
    """读取全局软件路径配置"""
    software_paths = {}
    if not os.path.exists(conf_path):
        print(f"[错误] 找不到配置文件: {conf_path}", file=sys.stderr)
        return software_paths
    with open(conf_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'): continue
            parts = line.split('\t')
            if len(parts) >= 2:
                software_paths[parts[0].strip()] = parts[1].strip()
    return software_paths

def find_bam_file(sample, input_dir):
    """查找对应的排序后的 BAM"""
    patterns = [f"{sample}.sorted.bam", f"{sample}_*.sorted.bam"]
    for pattern in patterns:
        files = glob(os.path.join(input_dir, pattern))
        if files: return sorted(files)[0]
    raise FileNotFoundError(f"未找到样本 {sample} 的排序 BAM 文件")

def build_command(sample, in_bam, out_dir, args, software_paths):
    """构建 GATK MarkDuplicates 命令"""
    out_bam = os.path.join(out_dir, f"{sample}.mkdup.bam")
    out_metrics = os.path.join(out_dir, f"{sample}.mkdup_metrics.txt")
    gatk_exe = software_paths.get('gatk', 'gatk')
    
    # 构建命令：加入 Java 内存限制以防止 OutOfMemoryError
    cmd = [
        gatk_exe, "--java-options", f"-Xmx{args.memory}", "MarkDuplicates",
        "-I", in_bam,
        "-O", out_bam,
        "-M", out_metrics
    ]
    return cmd, out_bam

def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)
    software_paths = load_software_config(CONF_FILE)
    
    with open(args.sample_file) as f:
        samples = [s.strip() for s in f if s.strip()]

    if args.run == 0:
        with open(args.bash_script, 'w') as f_sh:
            f_sh.write("#!/bin/bash\n\n")
            for sample in samples:
                try:
                    in_bam = find_bam_file(sample, args.input_dir)
                    cmd, _ = build_command(sample, in_bam, args.output_dir, args, software_paths)
                    # 确保带引号的参数正确写入
                    f_sh.write(" ".join([f'"{c}"' if " " in c else c for c in cmd]) + "\n")
                except Exception as e: print(f"警告: {sample} {e}")
        os.chmod(args.bash_script, 0o755)
        print(f"脚本已生成: {args.bash_script}")
    else:
        for sample in samples:
            try:
                in_bam = find_bam_file(sample, args.input_dir)
                cmd, out_bam = build_command(sample, in_bam, args.output_dir, args, software_paths)
                print(f"正在处理: {sample}")
                subprocess.run(cmd, check=True)
            except Exception as e: print(f"错误: {sample} {e}")

if __name__ == '__main__':
    main()

