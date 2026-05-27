#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys

# 统一的软件配置文件路径
CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"

def parse_args():
    parser = argparse.ArgumentParser(description='VCF 转 BLUPf90 基因型矩阵 (工程化版：支持动态物种染色体设定)')
    parser.add_argument('-i', '--input_vcf', required=True, help='输入的纯净 VCF 文件 (.vcf.gz 或 .vcf)')
    parser.add_argument('-o', '--out_dir', default='./GS_ready_data', help='输出文件夹路径 (默认: ./GS_ready_data)')
    
    # ������ 新增核心参数：物种染色体对数
    parser.add_argument('--chr_set', type=int, default=29, help='物种常染色体对数 (牛: 29, 绵羊: 26, 猪: 18。默认: 29)')
    
    # 核心流水线控制参数
    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='0=生成脚本但不执行, 1=直接执行生成结果')
    parser.add_argument('-b', '--bash_script', default='run_vcf2blupf90.sh', help='生成的Bash脚本名称')
    return parser.parse_args()

def load_software_config(conf_path):
    """读取 software.conf 文件获取软件绝对路径"""
    software_paths = {}
    if os.path.exists(conf_path):
        with open(conf_path, 'r') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'): continue
                parts = line.split('\t')
                if len(parts) >= 2: 
                    software_paths[parts[0].strip()] = parts[1].strip()
    return software_paths

def main():
    args = parse_args()
    
    # 加载软件路径
    software_paths = load_software_config(CONF_FILE)
    plink_exe = software_paths.get('plink', 'plink')

    # 目录与文件路径管理
    os.makedirs(args.out_dir, exist_ok=True)
    final_output = os.path.join(args.out_dir, "yM.txt")
    temp_prefix = os.path.join(args.out_dir, "tmp_plink_convert")
    raw_file = f"{temp_prefix}.raw"

    cmds = []

    # ==========================================
    # Step 1: PLINK 矩阵转置与 0/1/2 编码
    # ������ 修改点：将 --chr-set 参数动态无缝衔接到 PLINK 命令中
    # ==========================================
    plink_cmd = f"{plink_exe} --vcf {args.input_vcf} --chr-set {args.chr_set} --recode A --out {temp_prefix} --allow-extra-chr"
    cmds.append({
        "desc": f"Step 1: 调用 PLINK 进行矩阵转置 (已设定物种常染色体对数: {args.chr_set})",
        "cmd": plink_cmd
    })

    # Step 2: AWK 高速清洗与拼接
    awk_cmd = f"awk 'NR>1 {{printf \"%s \", $2; for(i=7;i<=NF;i++) {{if($i==\"NA\") printf \"5\"; else printf $i}}; printf \"\\n\"}}' {raw_file} > {final_output}"
    cmds.append({
        "desc": f"Step 2: 提取基因型并转换为 BLUPf90 专用格式 -> {final_output}",
        "cmd": awk_cmd
    })

    # Step 3: 痕迹清理
    cleanup_cmd = f"rm -f {temp_prefix}.raw {temp_prefix}.log {temp_prefix}.nosex"
    cmds.append({
        "desc": "Step 3: 清理 PLINK 产生的临时垃圾文件",
        "cmd": cleanup_cmd
    })

    # 执行逻辑
    if args.run == 0:
        with open(args.bash_script, 'w') as f:
            f.write("#!/bin/bash\n")
            f.write("set -e\n\n")
            f.write(f"mkdir -p {args.out_dir}\n\n")
            
            for step in cmds:
                f.write(f"echo \"=> {step['desc']}\"\n")
                f.write(f"{step['cmd']}\n\n")
            f.write(f"echo \"✅ 转换全部完成！GS 基因型输入文件已生成: {final_output}\"\n")
        
        os.chmod(args.bash_script, 0o755)
        print(f"✅ 已成功生成转换脚本: {args.bash_script}")
        
    else:
        for step in cmds:
            print(f"\n=> {step['desc']}")
            subprocess.run(step['cmd'], shell=True, check=True)
            
        print(f"\n✅ 转换全部完成！GS 基因型输入文件已安全存放于: {os.path.abspath(final_output)}")

if __name__ == '__main__':
    main()
