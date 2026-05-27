#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
from glob import glob

# ==============================================================================
# 全局配置文件路径 (与你的流水线保持绝对一致)
CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"
# ==============================================================================

def parse_args():
    parser = argparse.ArgumentParser(description='Samtools: 为 BAM 文件建立索引 (.bai)')

    parser.add_argument('-i', '--input_dir', required=True, help='输入目录 (存放 BAM 文件的目录)')
    parser.add_argument('-s', '--sample_file', required=True, help='样本列表文件 (每行一个样本名)')
    
    # --- 新增参数 ---
    parser.add_argument('-ext', '--extension', help='指定特定的 BAM 后缀进行索引 (例如: mkdup.bam, sorted.bam)。若找到则优先使用，未找到则按默认顺序搜索。')

    # Samtools index 支持多线程加速
    parser.add_argument('-t', '--threads', type=int, default=4, help='使用的 CPU 线程数 (默认: 4)')

    # 流程控制参数
    parser.add_argument('--run', type=int, choices=[0,1], default=1,
                        help='执行模式: 0=仅生成脚本, 1=直接执行(默认)')
    parser.add_argument('-b', '--bash_script', default='run_samtools_index.sh',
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

def find_bam_file(sample, input_dir, user_ext=None):
    """
    搜索逻辑：
    1. 如果用户指定了 ext，优先查找 {sample}.{ext}
    2. 否则/若未找到，按照优先级查找：mkdup.bam -> _*.mkdup.bam -> sorted.bam
    """
    patterns = []
    
    # 如果用户指定了后缀，将其放入最高优先级
    if user_ext:
        # 移除用户可能输入的点号前缀，统一格式
        clean_ext = user_ext.lstrip('.')
        patterns.append(f"{sample}.{clean_ext}")
        patterns.append(f"{sample}_*.{clean_ext}")

    # 之前的默认搜索优先级
    patterns.extend([
        f"{sample}.mkdup.bam",
        f"{sample}_*.mkdup.bam",
        f"{sample}.sorted.bam"
    ])
    
    # 开始搜索
    for pattern in patterns:
        files = glob(os.path.join(input_dir, pattern))
        if files:
            # 找到匹配的第一个文件就返回
            return sorted(files)[0]

    raise FileNotFoundError(f"未找到样本 {sample} 的待索引 BAM 文件 (尝试了后缀: {user_ext if user_ext else '默认顺序'})")

def build_index_command(sample, in_bam, args, software_paths):
    """构建 samtools index 命令"""
    samtools_exe = software_paths.get('samtools', 'samtools')
    cmd = [
        samtools_exe, "index",
        "-@", str(args.threads),
        in_bam
    ]
    return cmd

def generate_shell_script(args, samples, software_paths):
    """生成可执行的Shell脚本"""
    script_path = args.bash_script
    script_dir = os.path.dirname(os.path.abspath(script_path)) or '.'
    os.makedirs(script_dir, exist_ok=True)

    with open(script_path, 'w') as f:
        f.write("#!/bin/bash\n")
        f.write("# 自动生成的 Samtools Index 脚本\n\n")

        for sample in samples:
            try:
                # 传入用户指定的 extension
                in_bam = find_bam_file(sample, args.input_dir, args.extension)
                cmd = build_index_command(sample, in_bam, args, software_paths)

                cmd_str = " ".join(cmd)
                f.write(cmd_str + "\n")

                print(f"已为样本 {sample} 生成命令")
            except Exception as e:
                print(f"处理样本 {sample} 时出错: {str(e)}", file=sys.stderr)

    os.chmod(script_path, 0o755)
    print(f"\n已生成可执行脚本: {script_path}")
    print(f"请使用以下命令运行: bash {script_path}")

def execute_index_commands(args, samples, software_paths):
    """直接执行 Samtools 命令"""
    for sample in samples:
        try:
            # 传入用户指定的 extension
            in_bam = find_bam_file(sample, args.input_dir, args.extension)
            cmd = build_index_command(sample, in_bam, args, software_paths)

            print(f"\n正在建立索引: {sample}")
            print(f"执行命令: {' '.join(cmd)}")

            subprocess.run(cmd, check=True)

            print(f"样本 {sample} 索引建立完成！")
        except subprocess.CalledProcessError as e:
            print(f"命令执行失败: {e.cmd}", file=sys.stderr)
            print(f"返回码: {e.returncode}", file=sys.stderr)
        except Exception as e:
            print(f"处理样本 {sample} 时出错: {str(e)}", file=sys.stderr)

def main():
    args = parse_args()

    if not os.path.exists(args.input_dir):
        print(f"错误: 输入目录 '{args.input_dir}' 不存在！", file=sys.stderr)
        sys.exit(1)

    software_paths = load_software_config(CONF_FILE)

    with open(args.sample_file) as f:
        samples = [s.strip() for s in f if s.strip()]

    if args.run == 0:
        generate_shell_script(args, samples, software_paths)
    else:
        execute_index_commands(args, samples, software_paths)

if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        print("\n程序被用户中断", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"\n程序运行出错: {str(e)}", file=sys.stderr)
        sys.exit(1)

