#!/usr/bin/env python3
import argparse
import os
import sys
from glob import glob
import re

def parse_args():
    parser = argparse.ArgumentParser(description='创建样本文件的符号链接')
    parser.add_argument('-i', '--input_dir', help='输入文件目录（简单配置文件格式时需要）')
    parser.add_argument('-o', '--output_dir', required=True, help='输出文件目录')
    parser.add_argument('-c', '--config_file', required=True, help='配置文件路径')
    parser.add_argument('-p', '--paired', action='store_true', 
                        help='双端测序模式（简单配置文件格式时需要）')
    parser.add_argument('--run', type=int, choices=[0,1], default=1,
                      help='执行模式: 0=仅生成脚本, 1=直接执行(默认)')
    parser.add_argument('-b', '--bash_script', default='create_links.sh',
                      help='Bash脚本名称(仅在run=0时有效)')
    return parser.parse_args()

def parse_config_file(config_file):
    """解析配置文件，提取样本信息和测序类型
    
    支持两种格式：
    1. 包含标签的完整配置文件
    2. 简单的两列文本文件（旧名称 新名称）
    """
    samples = []
    paired = None
    rawdata_dir = None
    config_type = None  # 标记配置文件类型
    
    with open(config_file, 'r') as f:
        content = f.read()
    
    # 检查是否是包含标签的完整配置文件
    if '<sample>' in content or 'rawdata =' in content:
        config_type = "full"
        # 解析测序类型
        type_match = re.search(r'type\s*=\s*(\w+)', content)
        if type_match:
            paired = (type_match.group(1).lower() == 'pe')
        
        # 解析原始数据目录
        rawdata_match = re.search(r'rawdata\s*=\s*(\S+)', content)
        if rawdata_match:
            rawdata_dir = rawdata_match.group(1)
        
        # 解析样本部分
        sample_section_match = re.search(r'<sample>\s*(.*?)(?=<|\Z)', content, re.DOTALL)
        if sample_section_match:
            sample_lines = sample_section_match.group(1).strip().split('\n')
            for line in sample_lines:
                # 跳过注释行和空行
                if line.startswith('#') or not line.strip():
                    continue
                
                # 分割行，处理制表符和空格分隔
                parts = re.split(r'\t|\s+', line.strip())
                if len(parts) >= 2:
                    old_name, new_name = parts[0], parts[1]
                    samples.append((old_name, new_name))
    else:
        # 处理简单的两列文本文件
        config_type = "simple"
        lines = content.strip().split('\n')
        for line in lines:
            # 跳过注释行和空行
            if line.startswith('#') or not line.strip():
                continue
            
            # 分割行，处理制表符和空格分隔
            parts = re.split(r'\t|\s+', line.strip())
            if len(parts) >= 2:
                old_name, new_name = parts[0], parts[1]
                samples.append((old_name, new_name))
    
    return samples, paired, rawdata_dir, config_type

def find_fastq_files(old_name, input_dir, paired):
    """查找样本对应的fastq文件"""
    if not paired:
        # 单端模式
        patterns = [
            f"{old_name}.f*q.gz",
            f"{old_name}.f*q",
            f"{old_name}*.f*q.gz",
            f"{old_name}*.f*q",
            f"{old_name}*.fastq.gz",
            f"{old_name}*.fastq"
        ]
        for pattern in patterns:
            files = glob(os.path.join(input_dir, pattern))
            if files:
                return sorted(files)[0], None
        return None, None
    else:
        # 双端模式
        r1_patterns = [
            f"{old_name}_R1*.f*q.gz",
            f"{old_name}_1*.f*q.gz",
            f"{old_name}.R1*.f*q.gz",
            f"{old_name}_R1*.f*q",
            f"{old_name}_1*.f*q",
            f"{old_name}.R1*.f*q",
            f"{old_name}_R1*.fastq.gz",
            f"{old_name}_1*.fastq.gz",
            f"{old_name}.R1*.fastq.gz",
            f"{old_name}_R1*.fastq",
            f"{old_name}_1*.fastq",
            f"{old_name}.R1*.fastq"
        ]
        
        r2_patterns = [
            f"{old_name}_R2*.f*q.gz",
            f"{old_name}_2*.f*q.gz",
            f"{old_name}.R2*.f*q.gz",
            f"{old_name}_R2*.f*q",
            f"{old_name}_2*.f*q",
            f"{old_name}.R2*.f*q",
            f"{old_name}_R2*.fastq.gz",
            f"{old_name}_2*.fastq.gz",
            f"{old_name}.R2*.fastq.gz",
            f"{old_name}_R2*.fastq",
            f"{old_name}_2*.fastq",
            f"{old_name}.R2*.fastq"
        ]
        
        r1_file, r2_file = None, None
        
        # 查找R1文件
        for pattern in r1_patterns:
            files = glob(os.path.join(input_dir, pattern))
            if files:
                r1_file = sorted(files)[0]
                break
        
        # 查找R2文件
        for pattern in r2_patterns:
            files = glob(os.path.join(input_dir, pattern))
            if files:
                r2_file = sorted(files)[0]
                break
        
        # 如果只找到一个文件，尝试推断另一个文件
        if r1_file and not r2_file:
            # 尝试基于R1文件名推断R2文件名
            for pattern in r1_patterns:
                if pattern in r1_file:
                    for r2_pattern in r2_patterns:
                        r2_candidate = r1_file.replace(pattern, r2_pattern)
                        if os.path.exists(r2_candidate):
                            r2_file = r2_candidate
                            break
                    if r2_file:
                        break
        
        return r1_file, r2_file

def generate_shell_script(args, samples, paired, input_dir):
    """生成可执行的Shell脚本"""
    script_path = args.bash_script
    script_dir = os.path.dirname(script_path) or '.'
    os.makedirs(script_dir, exist_ok=True)
    
    with open(script_path, 'w') as f:
        f.write("#!/bin/bash\n")
        f.write(f"# 自动创建的符号链接脚本\n")
        f.write(f"# 输入目录: {input_dir}\n")
        f.write(f"# 输出目录: {args.output_dir}\n\n")
        
        # 创建输出目录
        f.write(f"mkdir -p {args.output_dir}\n\n")
        
        for old_name, new_name in samples:
            r1, r2 = find_fastq_files(old_name, input_dir, paired)
            
            if not r1:
                f.write(f"# 警告: 未找到样本 {old_name} 的输入文件\n")
                continue
                
            if paired and r2:
                # 双端数据
                r1_ext = os.path.splitext(r1)[1]
                if r1_ext == '.gz':
                    r1_ext = os.path.splitext(os.path.splitext(r1)[0])[1] + r1_ext
                else:
                    r1_ext = os.path.splitext(r1)[1]
                
                r2_ext = os.path.splitext(r2)[1]
                if r2_ext == '.gz':
                    r2_ext = os.path.splitext(os.path.splitext(r2)[0])[1] + r2_ext
                else:
                    r2_ext = os.path.splitext(r2)[1]
                
                f.write(f"ln -sf \"{os.path.abspath(r1)}\" \"{args.output_dir}/{new_name}_1{r1_ext}\"\n")
                f.write(f"ln -sf \"{os.path.abspath(r2)}\" \"{args.output_dir}/{new_name}_2{r2_ext}\"\n")
                print(f"已为样本 {old_name} -> {new_name} 生成双端链接命令")
            else:
                # 单端数据
                ext = os.path.splitext(r1)[1]
                if ext == '.gz':
                    ext = os.path.splitext(os.path.splitext(r1)[0])[1] + ext
                else:
                    ext = os.path.splitext(r1)[1]
                
                f.write(f"ln -sf \"{os.path.abspath(r1)}\" \"{args.output_dir}/{new_name}{ext}\"\n")
                print(f"已为样本 {old_name} -> {new_name} 生成单端链接命令")
    
    os.chmod(script_path, 0o755)
    print(f"\n已生成可执行脚本: {script_path}")
    print(f"请使用以下命令运行: bash {script_path}")

def create_links(args, samples, paired, input_dir):
    """直接创建符号链接"""
    os.makedirs(args.output_dir, exist_ok=True)
    
    for old_name, new_name in samples:
        r1, r2 = find_fastq_files(old_name, input_dir, paired)
        
        if not r1:
            print(f"警告: 未找到样本 {old_name} 的输入文件", file=sys.stderr)
            continue
            
        try:
            if paired and r2:
                # 双端数据
                r1_ext = os.path.splitext(r1)[1]
                if r1_ext == '.gz':
                    r1_ext = os.path.splitext(os.path.splitext(r1)[0])[1] + r1_ext
                else:
                    r1_ext = os.path.splitext(r1)[1]
                
                r2_ext = os.path.splitext(r2)[1]
                if r2_ext == '.gz':
                    r2_ext = os.path.splitext(os.path.splitext(r2)[0])[1] + r2_ext
                else:
                    r2_ext = os.path.splitext(r2)[1]
                
                link1 = os.path.join(args.output_dir, f"{new_name}_1{r1_ext}")
                os.symlink(os.path.abspath(r1), link1)
                print(f"已创建链接: {old_name} -> {new_name}_1{r1_ext}")
                
                link2 = os.path.join(args.output_dir, f"{new_name}_2{r2_ext}")
                os.symlink(os.path.abspath(r2), link2)
                print(f"已创建链接: {old_name} -> {new_name}_2{r2_ext}")
            else:
                # 单端数据
                ext = os.path.splitext(r1)[1]
                if ext == '.gz':
                    ext = os.path.splitext(os.path.splitext(r1)[0])[1] + ext
                else:
                    ext = os.path.splitext(r1)[1]
                
                link = os.path.join(args.output_dir, f"{new_name}{ext}")
                os.symlink(os.path.abspath(r1), link)
                print(f"已创建链接: {old_name} -> {new_name}{ext}")
        except FileExistsError:
            print(f"警告: 链接已存在 {new_name}", file=sys.stderr)
        except Exception as e:
            print(f"创建链接时出错 {old_name} -> {new_name}: {str(e)}", file=sys.stderr)

def main():
    args = parse_args()
    
    # 解析配置文件
    samples, config_paired, rawdata_dir, config_type = parse_config_file(args.config_file)
    
    if not samples:
        print("错误: 配置文件中未找到样本信息", file=sys.stderr)
        sys.exit(1)
    
    # 根据配置文件类型确定输入目录和测序类型
    if config_type == "full":
        # 完整配置文件：从配置文件中读取输入目录和测序类型
        input_dir = rawdata_dir
        paired = config_paired
        
        if not input_dir:
            print("错误: 完整配置文件中未指定rawdata目录", file=sys.stderr)
            sys.exit(1)
            
        if paired is None:
            print("错误: 完整配置文件中未指定测序类型(type)", file=sys.stderr)
            sys.exit(1)
            
    else:
        # 简单配置文件：从命令行参数获取输入目录和测序类型
        if not args.input_dir:
            print("错误: 简单配置文件格式需要指定输入目录(-i)", file=sys.stderr)
            sys.exit(1)
            
        input_dir = args.input_dir
        paired = args.paired
    
    print(f"配置文件类型: {config_type}")
    print(f"找到 {len(samples)} 个样本")
    print(f"输入目录: {input_dir}")
    print(f"输出目录: {args.output_dir}")
    print(f"测序类型: {'双端' if paired else '单端'}")
    
    if args.run == 0:
        generate_shell_script(args, samples, paired, input_dir)
    else:
        create_links(args, samples, paired, input_dir)

if __name__ == '__main__':
    try:
        main()
    except KeyboardInterrupt:
        print("\n程序被用户中断", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"\n程序运行出错: {str(e)}", file=sys.stderr)
        sys.exit(1)

