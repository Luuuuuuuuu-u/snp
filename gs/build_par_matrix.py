#!/usr/bin/env python3
import argparse
import os
import sys

def parse_args():
    parser = argparse.ArgumentParser(description='BLUPf90 参数生成器 (多性状支持版)')
    parser.add_argument('--action', choices=['build', 'patch'], required=True)
    
    parser.add_argument('-d', '--data', help='表型数据')
    parser.add_argument('-p', '--ped', help='系谱数据')
    parser.add_argument('-g', '--geno', help='基因型数据')
    # ������ 重点支持多个性状
    parser.add_argument('--traits', type=str, nargs='+', help='性状列 (可多个)')
    parser.add_argument('--animal', type=str, help='个体ID列')
    parser.add_argument('--fixed', type=str, nargs='+', help='固定效应列')
    parser.add_argument('--mode', choices=['pregs', 'aireml', 'blup'])
    
    # ������ 重点改为接收文件路径
    parser.add_argument('--res_file', help='残差方差矩阵文件 (不填则自动生成占位矩阵)')
    parser.add_argument('--gen_file', help='遗传方差矩阵文件 (不填则自动生成占位矩阵)')
    
    parser.add_argument('--target_par', default='renf90.par')
    return parser.parse_args()

def resolve_col(data_file, col_id):
    if col_id.isdigit(): return int(col_id)
    with open(data_file, 'r') as f: header = f.readline().strip().split()
    if col_id in header: return header.index(col_id) + 1
    else: sys.exit(1)

def get_matrix_string(num_traits, file_path):
    """如果提供了真实矩阵文件，就读文件；否则自动生成 N*N 的安全初始矩阵"""
    if file_path and os.path.exists(file_path):
        with open(file_path, 'r') as f:
            return f.read().strip()
    else:
        # 生成安全的初始方差矩阵 (对角线为1.0，协方差为0.1)
        matrix = []
        for r in range(num_traits):
            row = ["1.0" if r == c else "0.1" for c in range(num_traits)]
            matrix.append(" ".join(row))
        return "\n".join(matrix)

def do_build(args):
    cols = {
        'traits': [str(resolve_col(args.data, t)) for t in args.traits],
        'animal': resolve_col(args.data, args.animal),
        'fixed': [resolve_col(args.data, fx) for fx in args.fixed]
    }
    num_traits = len(cols['traits'])
    
    res_str = get_matrix_string(num_traits, args.res_file)
    gen_str = get_matrix_string(num_traits, args.gen_file)

    with open("renumf90.par", 'w') as f:
        f.write(f"DATAFILE\n{args.data}\nTRAITS\n{' '.join(cols['traits'])}\nFIELDS_PASSED TO OUTPUT\n{cols['animal']}\nWEIGHT(S)\n\n")
        
        f.write(f"RESIDUAL_VARIANCE\n{res_str}\n")
        for fx in cols['fixed']: f.write(f"EFFECT\n{fx} cross alpha\n")
        f.write(f"EFFECT\n{cols['animal']} cross alpha\nRANDOM\nanimal\nFILE\n{args.ped}\nFILE_POS\n1 2 3 0 0\nSNP_FILE\n{args.geno}\nPED_DEPTH\n0\n")
        f.write(f"(CO)VARIANCES\n{gen_str}\n")
        
        f.write("\nOPTION missing -999\nOPTION maxsnp 50000000\nOPTION alpha_size 25\n")
        if args.mode == 'pregs': f.write("OPTION saveHinv\nOPTION saveHinvOrig\n")
        elif args.mode == 'aireml': f.write("OPTION method VCE\nOPTION EM-REML 100\nOPTION use_yams\n")
        elif args.mode == 'blup': f.write("OPTION sol se\nOPTION use_yams\n")
    print(f"✅ renumf90.par ({args.mode} 模式, {num_traits}性状) 生成完毕。")

def do_patch(args):
    with open(args.target_par, 'r') as f: lines = f.readlines()
    with open(args.target_par, 'w') as f:
        i = 0
        while i < len(lines):
            line = lines[i]
            if "RANDOM_TYPE" in line and ("add_animal" in lines[i+1] or "animal" in lines[i+1]):
                f.write(line)
                f.write(" user_file\n FILE\n Hinv.txt\n")
                i += 2; continue
            f.write(line)
            i += 1

if __name__ == '__main__':
    args = parse_args()
    if args.action == 'build': do_build(args)
    elif args.action == 'patch': do_patch(args)

