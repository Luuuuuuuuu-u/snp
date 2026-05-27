#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys
from glob import glob

# ==============================================================================
# 全局配置文件路径 (保持与你的流水线绝对一致)
CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"
# ==============================================================================

def parse_args():
    parser = argparse.ArgumentParser(description='GATK: HaplotypeCaller 单样本变异检测 (生成 GVCF)')
    
    parser.add_argument('-i', '--input_dir', required=True, help='输入目录 (含 BAM 及索引 .bai 文件)')
    parser.add_argument('-o', '--output_dir', required=True, help='输出目录 (存放 .g.vcf.gz 文件)')
    parser.add_argument('-s', '--sample_file', required=True, help='样本列表文件 (每行一个样本名)')
    
    # 变异检测必备的核心参数
    parser.add_argument('-R', '--reference', required=True, help='参考基因组文件 (.fasta / .fa)')
    
    # 性能优化参数
    parser.add_argument('-m', '--memory', type=str, default="8G", help='分配给 GATK 的最大 Java 内存 (默认: 8G)')
    parser.add_argument('-t', '--threads', type=int, default=4, help='分配给底层 HMM 算法的 C++ 线程数 (默认: 4)')
    
    # 流程控制
    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='执行模式: 0=仅生成脚本, 1=直接执行(默认)')
    parser.add_argument('-b', '--bash_script', default='run_hc.sh', help='生成的Bash脚本名称(run=0时有效)')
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
            if not line or line.startswith('#'): continue
            parts = line.split('\t')
            if len(parts) >= 2:
                software_paths[parts[0].strip()] = parts[1].strip()
    return software_paths

def find_bam_file(sample, input_dir):
    """
    智能查找待分析的 BAM 文件
    依然遵循去重优先的原则
    """
    patterns = [
        f"{sample}.mkdup.bam",
        f"{sample}_*.mkdup.bam",
        f"{sample}.sorted.bam"
    ]
    for pattern in patterns:
        files = glob(os.path.join(input_dir, pattern))
        if files: return sorted(files)[0]
    raise FileNotFoundError(f"未找到样本 {sample} 的 BAM 文件！")

def build_hc_command(sample, in_bam, args, software_paths):
    """构建 GATK HaplotypeCaller 命令"""
    # 强制输出为压缩版的 g.vcf.gz 以节省巨量空间
    out_vcf = os.path.join(args.output_dir, f"{sample}.g.vcf.gz")
    gatk_exe = software_paths.get('gatk', 'gatk')
    
    # 核心指令逻辑: 使用 -ERC GVCF 模式
    cmd = [
        gatk_exe, "--java-options", f"-Xmx{args.memory}", "HaplotypeCaller",
        "-R", args.reference,
        "-I", in_bam,
        "-O", out_vcf,
        "-ERC", "GVCF",
        "--native-pair-hmm-threads", str(args.threads)
    ]
    
    return cmd, out_vcf

def generate_shell_script(args, samples, software_paths):
    """生成可执行的Shell脚本"""
    script_path = args.bash_script
    os.makedirs(os.path.dirname(os.path.abspath(script_path)) or '.', exist_ok=True)

    with open(script_path, 'w') as f:
        f.write("#!/bin/bash\n# 自动生成的 GATK HaplotypeCaller 脚本\n\n")
        for sample in samples:
            try:
                in_bam = find_bam_file(sample, args.input_dir)
                cmd, _ = build_hc_command(sample, in_bam, args, software_paths)
                # 处理带空格的参数
                cmd_str_parts = [f'"{p}"' if " " in p else p for p in cmd]
                f.write(" ".join(cmd_str_parts) + "\n")
                print(f"已为样本 {sample} 生成命令")
            except Exception as e:
                print(f"处理样本 {sample} 时出错: {str(e)}", file=sys.stderr)

    os.chmod(script_path, 0o755)
    print(f"\n已生成可执行脚本: {script_path}")

def execute_hc_commands(args, samples, software_paths):
    """直接执行 GATK 命令"""
    for sample in samples:
        try:
            in_bam = find_bam_file(sample, args.input_dir)
            cmd, out_vcf = build_hc_command(sample, in_bam, args, software_paths)

            print(f"\n[{sample}] 正在运行 HaplotypeCaller (这可能需要较长时间)...")
            # print(f"执行命令: {' '.join(cmd)}")
            
            subprocess.run(cmd, check=True)
            print(f"[{sample}] 变异检测完成！结果已生成: {out_vcf}")
        except subprocess.CalledProcessError as e:
            print(f"命令执行失败: {e.cmd}", file=sys.stderr)
        except Exception as e:
            print(f"处理样本 {sample} 时出错: {str(e)}", file=sys.stderr)

def main():
    args = parse_args()
    
    # 基本检查
    if not os.path.exists(args.reference):
        print(f"致命错误: 找不到参考基因组文件 '{args.reference}'", file=sys.stderr)
        sys.exit(1)
        
    os.makedirs(args.output_dir, exist_ok=True)
    software_paths = load_software_config(CONF_FILE)

    with open(args.sample_file) as f:
        samples = [s.strip() for s in f if s.strip()]

    if args.run == 0:
        generate_shell_script(args, samples, software_paths)
    else:
        execute_hc_commands(args, samples, software_paths)

if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        print("\n程序被用户中断", file=sys.stderr)
        sys.exit(1)

