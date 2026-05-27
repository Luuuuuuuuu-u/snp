#!/usr/bin/env python3
import argparse
import os

def main():
    parser = argparse.ArgumentParser(description='生成端到端 Bash 流水线 (支持多性状)')
    parser.add_argument('-d', '--data', required=True)
    parser.add_argument('-p', '--ped', required=True)
    parser.add_argument('-g', '--geno', required=True)
    parser.add_argument('--traits', nargs='+', required=True, help='输入多个性状表头')
    parser.add_argument('--animal', required=True)
    parser.add_argument('--fixed', nargs='+', required=True)
    parser.add_argument('-w', '--work_dir', default='.')
    args = parser.parse_args()

    os.makedirs(args.work_dir, exist_ok=True)
    sh_file = os.path.join(args.work_dir, "run_multi_gs.sh")
    
    SCRIPT_DIR = "/home/lujun/pipeline/script"
    fixed_str = " ".join(args.fixed)
    traits_str = " ".join(args.traits)
    
    with open(sh_file, 'w') as f:
        f.write("#!/bin/bash\nset -e\n\n")
        f.write(f"cd {os.path.abspath(args.work_dir)}\n\n")
        
        f.write("echo '=> 第 1 步: 生成 preGSf90 参数 (使用初始矩阵)'\n")
        f.write(f"python {SCRIPT_DIR}/build_par_matrix.py --action build -d {args.data} -p {args.ped} -g {args.geno} --traits {traits_str} --animal {args.animal} --fixed {fixed_str} --mode pregs\n")
        f.write("echo 'renumf90.par' | renumf90\n")
        f.write("echo 'renf90.par' | preGSf90\n\n")
        
        f.write("echo '=> 第 2 步: 生成 aireml90 参数并估算方差'\n")
        f.write(f"python {SCRIPT_DIR}/build_par_matrix.py --action build -d {args.data} -p {args.ped} -g {args.geno} --traits {traits_str} --animal {args.animal} --fixed {fixed_str} --mode aireml\n")
        f.write("echo 'renumf90.par' | renumf90\n")
        f.write("echo 'renf90.par' | aireml90 > aireml.log\n\n")
        
        f.write("echo '=> 第 3 步: 提取真实矩阵文件'\n")
        # 直接运行解析器，它会生成 final_res.txt 和 final_gen.txt
        f.write(f"python {SCRIPT_DIR}/parse_log_matrix.py aireml.log\n\n")
        
        f.write("echo '=> 第 4 步: 带入真实矩阵，生成最终参数文件'\n")
        f.write(f"python {SCRIPT_DIR}/build_par_matrix.py --action build -d {args.data} -p {args.ped} -g {args.geno} --traits {traits_str} --animal {args.animal} --fixed {fixed_str} --mode blup --res_file final_res.txt --gen_file final_gen.txt\n")
        f.write("echo 'renumf90.par' | renumf90\n\n")
        
        f.write("echo '=> 第 5 步: 修补 renf90.par，挂载 Hinv 矩阵'\n")
        f.write(f"python {SCRIPT_DIR}/build_par_matrix.py --action patch --target_par renf90.par\n\n")
        
        f.write("echo '=> 第 6 步: 决战多性状 GEBV'\n")
        f.write("echo 'renf90.par' | blupf90\n")
        
    os.chmod(sh_file, 0o755)
    print(f"✅ 多性状剧本已生成: {sh_file}")

if __name__ == '__main__':
    main()

