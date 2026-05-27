#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
from glob import glob

# ==============================================================================
# 全局配置文件路径 (保持与之前统一)
CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"
# ==============================================================================

def parse_args():
    parser = argparse.ArgumentParser(description='GATK: 标记 BAM 文件中的 PCR 重复 (MarkDuplicates)')
    parser.add_argument('-i', '--input_dir', required=True, help='输入目录 (Samtools 排序后的 BAM 所在目录)')
    parser.add_argument('-o', '--output_dir', required=True, help='输出目录 (去重后的 BAM 及 Metrics 存放地)')
    parser.add_argument('-s', '--sample_file', required=True, help='样本列表文件 (每行一个样本名)')
    
    # GATK 特有参数 (防止 Java 内存溢出)
    parser.add_argument('-m', '--memory', type=str, default="8G", help='分配给 GATK 的最大 Java 内存 (默认: 8G)')
    
    # 流程控制参数
    parser.add_argument('--run', type=int, choices=[0,1], default=1,
                        help='执行模式: 0=仅生成脚本, 1=直接执行(默认)')
    parser.add_argument('-b', '--bash_script', default='run_markdup.sh',
                        help='Bash脚本名称(仅在run=0时有效)')
    return parser.parse_args()

def load_software_config(conf_path):
    """读取全局软件路径配置文件"""
    software_paths = {}
    if not os.path.exists(conf_path):
        print(f"[警告] 未找到配置文件 '{conf_path}'，将回退使用系统全局环境变量。", file=sys.stderr)
        return software_paths

    with open(conf_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) >= 2:
                software_paths[parts[0].strip()] = parts[1].strip()
                
    return software_paths

def find_bam_file(sample, input_dir):
    """查找样本对应的 Sorted BAM 文件"""
    patterns = [
        f"{sample}.sorted.bam",
        f"{sample}_*.sorted.bam"
    ]
    for pattern in patterns:
        files = glob(os.path.join(input_dir, pattern))
        if files:
            return sorted(files)[0]
            
    raise FileNotFoundError(f"未找到样本 {sample} 的 .sorted.bam 输入文件")

def build_markdup_command(sample, in_bam, out_dir, args, software_paths):
    """构建 GATK MarkDuplicates 命令"""
    out_bam = os.path.join(out_dir, f"{sample}.mkdup.bam")
    out_metrics = os.path.join(out_dir, f"{sample}.mkdup_metrics.txt")
    
    # 获取 GATK 路径
    gatk_exe = software_paths.get('gatk', 'gatk')
    
    # 构建带有 Java 内存控制的命令
    # 例如: gatk --java-options "-Xmx8G" MarkDuplicates ...
    cmd = [
        gatk_exe, 
        "--java-options", f"-Xmx{args.memory}", 
        "MarkDuplicates",
        "-I", in_bam,
        "-O", out_bam,
        "-M", out_metrics
    ]
    
    return cmd, out_bam

def generate_shell_script(args, samples, software_paths):
    """生成可执行的Shell脚本"""
    script_path = args.bash_script
    script_dir = os.path.dirname(os.path.abspath(script_path)) or '.'
    os.makedirs(script_dir, exist_ok=True)

    with open(script_path, 'w') as f:
        f.write("#!/bin/bash\n")
        f.write("# 自动生成的 GATK MarkDuplicates 脚本\n\n")

        for sample in samples:
            try:
                in_bam = find_bam_file(sample, args.input_dir)
                cmd, _ = build_markdup_command(sample, in_bam, args.output_dir, args, software_paths)
                
                # 拼接时注意给带空格的参数加上引号
                cmd_str_parts = []
                for part in cmd:
                    if " " in part:
                        cmd_str_parts.append(f'"{part}"')
                    else:
                        cmd_str_parts.append(part)
                        
                f.write(" ".join(cmd_str_parts) + "\n")
                print(f"已为样本 {sample} 生成命令")
            except Exception as e:
                print(f"处理样本 {sample} 时出错: {str(e)}", file=sys.stderr)

    os.chmod(script_path, 0o755)
    print(f"\n已生成可执行脚本: {script_path}")
    print(f"请使用以下命令运行: bash {script_path}")

def execute_markdup_commands(args, samples, software_paths):
    """直接执行 GATK 命令"""
    for sample in samples:
        try:
            in_bam = find_bam_file(sample, args.input_dir)
            cmd, out_bam = build_markdup_command(sample, in_bam, args.output_dir, args, software_paths)

            print(f"\n正在执行去重: {sample}")
            print(f"执行命令: {' '.join(cmd)}")

            subprocess.run(cmd, check=True)
                
            print(f"样本 {sample} 去重完成，已生成: {out_bam}")
        except subprocess.CalledProcessError as e:
            print(f"命令执行失败: {e.cmd}", file=sys.stderr)
            print(f"返回码: {e.returncode}", file=sys.stderr)
        except Exception as e:
            print(f"处理样本 {sample} 时出错: {str(e)}", file=sys.stderr)

def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    software_paths = load_software_config(CONF_FILE)

    with open(args.sample_file) as f:
        samples = [s.strip() for s in f if s.strip()]

    if args.run == 0:
        generate_shell_script(args, samples, software_paths)
    else:
        execute_markdup_commands(args, samples, software_paths)

if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        print("\n程序被用户中断", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"\n程序运行出错: {str(e)}", file=sys.stderr)
        sys.exit(1)

