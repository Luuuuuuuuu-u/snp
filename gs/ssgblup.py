#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys

# 统一的软件配置文件路径
CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"

def parse_args():
    parser = argparse.ArgumentParser(description='ssGBLUP 自动化核心计算流水线 (构建 H 矩阵 + AIREML 估算方差)')
    
    # 核心工作目录 (之前生成的 par 文件和 yM.txt 必须在这个目录下)
    parser.add_argument('-d', '--work_dir', required=True, help='工作目录路径 (包含 yM.txt 和生成的 .par 参数文件)')
    
    # 核心流水线控制参数
    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='0=生成脚本但不执行, 1=直接执行生成结果')
    parser.add_argument('-b', '--bash_script', default='run_blupf90_step1_2.sh', help='生成的Bash脚本名称')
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
    
    # 加载 BLUPf90 系列软件路径 (如果没配置，默认使用环境变量名)
    software_paths = load_software_config(CONF_FILE)
    renumf90 = software_paths.get('renumf90', 'renumf90')
    pregsf90 = software_paths.get('preGSf90', 'preGSf90')
    aireml90 = software_paths.get('aireml90', 'aireml90')

    # 确保工作目录存在
    work_dir = os.path.abspath(args.work_dir)
    if not os.path.exists(work_dir):
        print(f"❌ 错误: 工作目录 {work_dir} 不存在！")
        sys.exit(1)

    cmds = []

    # ==========================================
    # 战役一：使用 preGSf90 构建 H 逆矩阵
    # ==========================================
    # 1. 重编码 preGSF 参数
    cmds.append({
        "desc": "战役 1-1: 针对 preGSf90 进行数据重编码 (renumf90)",
        "cmd": f"cd {work_dir} && echo 'renumf90_preGSF.par' | {renumf90}"
    })
    
    # 2. 运行 preGSf90 生成 Hinv.txt
    cmds.append({
        "desc": "战役 1-2: 运行 preGSf90 构建 H 逆矩阵 (生成 Hinv.txt)",
        "cmd": f"cd {work_dir} && echo 'renf90.par' | {pregsf90}"
    })

    # ==========================================
    # 战役二：使用 aireml90 估算方差组分
    # ==========================================
    # 3. 重编码 airemlf90 参数
    cmds.append({
        "desc": "战役 2-1: 针对 aireml90 进行数据重编码 (renumf90)",
        "cmd": f"cd {work_dir} && echo 'renumf90_airemlf90.par' | {renumf90}"
    })
    
    # 4. 运行 aireml90 并将结果输出到日志
    log_file = "aireml_variance_results.log"
    cmds.append({
        "desc": f"战役 2-2: 运行 aireml90 估算方差，结果保存至 {log_file}",
        "cmd": f"cd {work_dir} && echo 'renf90.par' | {aireml90} | tee {log_file}"
    })

    # ==========================================
    # 执行逻辑：写脚本 or 跑命令
    # ==========================================
    if args.run == 0:
        script_path = os.path.join(work_dir, args.bash_script)
        with open(script_path, 'w') as f:
            f.write("#!/bin/bash\n")
            f.write("set -e\n\n")
            
            for step in cmds:
                f.write(f"echo \"=> {step['desc']}\"\n")
                f.write(f"{step['cmd']}\n\n")
                
            f.write("echo '==================================================='\n")
            f.write("echo '✅ 前置计算全部完成！'\n")
            f.write(f"echo '下一步：请打开 {log_file}，找到收敛后的方差值。'\n")
            f.write("echo '然后修改 renf90.par，手动运行 blupf90 求解最终育种值。'\n")
            f.write("echo '==================================================='\n")
            
        os.chmod(script_path, 0o755)
        print(f"✅ 已在工作目录生成核心计算脚本: {script_path}")
        print(f"运行方式: cd {work_dir} && bash {args.bash_script}")
        
    else:
        for step in cmds:
            print(f"\n=> {step['desc']}")
            # 使用 shell=True 以支持管道符和目录切换
            subprocess.run(step['cmd'], shell=True, check=True)
            
        print("\n===================================================")
        print("✅ 前置计算全部完成！")
        print(f"下一步：请打开工作目录下的 aireml_variance_results.log")
        print("找到收敛后的遗传方差和残差方差，修改 renf90.par，然后运行 blupf90。")
        print("===================================================")

if __name__ == '__main__':
    main()

