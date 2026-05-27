#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
from glob import glob

# ==============================================================================
# 全局配置文件路径 (请在这里指定 software.conf 的绝对路径)
CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"
# ==============================================================================

def parse_args():
    parser = argparse.ArgumentParser(description='Samtools: 将 SAM 文件转换为按坐标排序的 BAM 文件')
    parser.add_argument('-i', '--input_dir', required=True, help='输入文件目录 (BWA 生成的 SAM 文件所在目录)')
    parser.add_argument('-o', '--output_dir', required=True, help='输出文件目录 (Sorted BAM 存放地)')
    parser.add_argument('-s', '--sample_file', required=True, help='样本列表文件 (每行一个样本名)')
    
    # Samtools sort 特有参数
    parser.add_argument('-t', '--threads', type=int, default=8, help='使用的 CPU 线程数 (默认: 8)')
    parser.add_argument('-m', '--memory', type=str, help='每个线程分配的最大内存，例如 2G, 4G (可选，防止撑爆内存)')
    
    # 流程控制参数
    parser.add_argument('--run', type=int, choices=[0,1], default=1,
                        help='执行模式: 0=仅生成脚本, 1=直接执行(默认)')
    parser.add_argument('-b', '--bash_script', default='run_samtools_sort.sh',
                        help='Bash脚本名称(仅在run=0时有效)')
    return parser.parse_args()

def load_software_config(conf_path):
    """
    读取全局软件路径配置文件 (Tab分隔)
    """
    software_paths = {}
    if not os.path.exists(conf_path):
        print(f"[警告] 未找到配置文件 '{conf_path}'，将回退使用系统全局环境变量。", file=sys.stderr)
        return software_paths

    with open(conf_path, 'r') as f:
        for line in f:
            line = line.strip()
            # 忽略空行和注释行
            if not line or line.startswith('#'):
                continue
            
            # 使用制表符 (\t) 分割
            parts = line.split('\t')
            if len(parts) >= 2:
                software_name = parts[0].strip()
                software_path = parts[1].strip()
                software_paths[software_name] = software_path
                
    return software_paths

def find_sam_file(sample, input_dir):
    """查找样本对应的 SAM 文件"""
    patterns = [
        f"{sample}.sam",
        f"{sample}_*.sam"
    ]
    for pattern in patterns:
        files = glob(os.path.join(input_dir, pattern))
        if files:
            return sorted(files)[0]
            
    raise FileNotFoundError(f"未找到样本 {sample} 的 .sam 输入文件")

def build_sort_command(sample, in_sam, out_dir, args, software_paths):
    """构建 samtools sort 命令"""
    out_bam = os.path.join(out_dir, f"{sample}.sorted.bam")
    
    # 从解析好的配置字典中提取 samtools 路径，如果没配置则默认用 'samtools'
    samtools_exe = software_paths.get('samtools', 'samtools')
    
    cmd = [
        samtools_exe, "sort",
        "-@", str(args.threads),
        "-O", "bam",
        "-o", out_bam
    ]
    
    # 如果指定了单线程内存上限，添加 -m 参数
    if args.memory:
        cmd.extend(["-m", args.memory])
        
    cmd.append(in_sam)
    return cmd, out_bam

def generate_shell_script(args, samples, software_paths):
    """生成可执行的Shell脚本"""
    script_path = args.bash_script
    script_dir = os.path.dirname(os.path.abspath(script_path)) or '.'
    os.makedirs(script_dir, exist_ok=True)

    with open(script_path, 'w') as f:
        f.write("#!/bin/bash\n")
        f.write("# 自动生成的 Samtools 排序脚本\n\n")

        for sample in samples:
            try:
                in_sam = find_sam_file(sample, args.input_dir)
                cmd, _ = build_sort_command(sample, in_sam, args.output_dir, args, software_paths)
                
                cmd_str = " ".join(cmd)
                f.write(cmd_str + "\n")
                
                print(f"已为样本 {sample} 生成命令")
            except Exception as e:
                print(f"处理样本 {sample} 时出错: {str(e)}", file=sys.stderr)

    os.chmod(script_path, 0o755)
    print(f"\n已生成可执行脚本: {script_path}")
    print(f"请使用以下命令运行: bash {script_path}")

def execute_sort_commands(args, samples, software_paths):
    """直接执行 samtools sort 命令"""
    for sample in samples:
        try:
            in_sam = find_sam_file(sample, args.input_dir)
            cmd, out_bam = build_sort_command(sample, in_sam, args.output_dir, args, software_paths)

            print(f"\n正在排序压缩样本: {sample}")
            print(f"执行命令: {' '.join(cmd)}")

            subprocess.run(cmd, check=True)
                
            print(f"样本 {sample} 排序完成，已生成: {out_bam}")
        except subprocess.CalledProcessError as e:
            print(f"命令执行失败: {e.cmd}", file=sys.stderr)
            print(f"返回码: {e.returncode}", file=sys.stderr)
        except Exception as e:
            print(f"处理样本 {sample} 时出错: {str(e)}", file=sys.stderr)

def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    # 1. 直接读取脚本顶部硬编码的统一配置文件
    software_paths = load_software_config(CONF_FILE)

    # 2. 读取样本列表
    with open(args.sample_file) as f:
        samples = [s.strip() for s in f if s.strip()]

    # 3. 运行流程
    if args.run == 0:
        generate_shell_script(args, samples, software_paths)
    else:
        execute_sort_commands(args, samples, software_paths)

if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        print("\n程序被用户中断", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"\n程序运行出错: {str(e)}", file=sys.stderr)
        sys.exit(1)
