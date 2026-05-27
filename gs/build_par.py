#!/usr/bin/env python3
import argparse
import os
import sys

def parse_args():
    parser = argparse.ArgumentParser(description='BLUPf90 智能参数生成器 (彻底告别硬编码占位符)')
    parser.add_argument('--action', choices=['build', 'patch'], required=True)
    
    # 核心数据映射
    parser.add_argument('-d', '--data', help='表型数据')
    parser.add_argument('-p', '--ped', help='系谱数据')
    parser.add_argument('-g', '--geno', help='基因型数据')
    parser.add_argument('--traits', type=str, nargs='+', help='性状列 (可多个)')
    parser.add_argument('--animal', type=str, help='个体ID列')
    parser.add_argument('--fixed', type=str, nargs='+', help='固定效应列')
    parser.add_argument('--diag', type=str, help='额外随机效应列 (如: 环境/母体效应)')
    
    # 运行模式与方差注入
    parser.add_argument('--mode', choices=['pregs', 'aireml', 'blup'])
    parser.add_argument('--res_file', help='提供真实残差矩阵的 txt 文件路径')
    parser.add_argument('--gen_file', help='提供真实遗传矩阵的 txt 文件路径')
    
    parser.add_argument('--target_par', default='renf90.par')
    return parser.parse_args()

def resolve_col(data_file, col_id):
    """智能列名转列号"""
    if col_id.isdigit(): return int(col_id)
    with open(data_file, 'r') as f: header = f.readline().strip().split()
    if col_id in header: return header.index(col_id) + 1
    else: 
        print(f"❌ 错误: 表头里找不到 '{col_id}'")
        sys.exit(1)

def get_variance_matrix(num_traits, file_path, diag_val="1.0"):
    """
    核心智能逻辑：
    如果传了真实文件，就原封不动地读出来；
    如果没有传文件（前两步），则自动生成数学合法的启动矩阵，绝不用 12345 糊弄。
    """
    if file_path and os.path.exists(file_path):
        with open(file_path, 'r') as f:
            return f.read().strip()
    
    # 自动生成初始矩阵 (单性状是 1.0；多性状是对角线 1.0, 协方差 0.1)
    if num_traits == 1:
        return diag_val
    else:
        matrix = []
        for r in range(num_traits):
            row = [diag_val if r == c else "0.1" for c in range(num_traits)]
            matrix.append(" ".join(row))
        return "\n".join(matrix)

def do_build(args):
    """严格按照你提供的模板顺序，全自动组装 par 文件"""
    cols = {
        'traits': [str(resolve_col(args.data, t)) for t in args.traits],
        'animal': resolve_col(args.data, args.animal),
        'fixed': [resolve_col(args.data, fx) for fx in args.fixed],
        'diag': resolve_col(args.data, args.diag) if args.diag else None
    }
    num_traits = len(cols['traits'])
    
    # 获取真正的方差数据或合法的启动矩阵
    res_str = get_variance_matrix(num_traits, args.res_file, "100.0")
    gen_str = get_variance_matrix(num_traits, args.gen_file, "50.0")

    with open("renumf90.par", 'w') as f:
        # 1. 基础数据定义
        f.write(f"DATAFILE\n{args.data}\n")
        f.write(f"TRAITS\n{' '.join(cols['traits'])}\n")
        f.write(f"FIELDS_PASSED TO OUTPUT\n{cols['animal']}\n")
        f.write("WEIGHT(S)\n\n")
        
        # 2. 残差方差
        f.write(f"RESIDUAL_VARIANCE\n{res_str}\n")
        
        # 3. 效应定义 (固定效应在前，按顺序排)
        for fx in cols['fixed']: 
            f.write(f"EFFECT\n{fx} cross alpha\n")
            
        # 4. 核心遗传效应与系谱/基因组文件 (严格按模板要求挂载在动物效应后)
        f.write(f"EFFECT\n{cols['animal']} cross alpha\n")
        f.write(f"RANDOM\nanimal\n")
        f.write(f"FILE\n{args.ped}\n")
        f.write(f"FILE_POS\n1 2 3 0 0\n")
        f.write(f"SNP_FILE\n{args.geno}\n")
        f.write("PED_DEPTH\n0\n")
        f.write(f"(CO)VARIANCES\n{gen_str}\n")
        
        # 5. 可选的附加随机效应 (Diagonal)
        if cols['diag']:
            diag_str = get_variance_matrix(num_traits, None, "10.0")
            f.write(f"EFFECT\n{cols['diag']} cross alpha\n")
            f.write("RANDOM\ndiagonal\n")
            f.write(f"(CO)VARIANCES\n{diag_str}\n")
        
        # 6. 系统底层参数与模式特有参数
        f.write("\nOPTION missing -999\n")
        f.write("OPTION maxsnp 50000000\n")
        f.write("OPTION alpha_size 25\n")
        f.write("OPTION max_string_readline 800\n")
        f.write("OPTION max_field_readline 100\n")
        
        if args.mode == 'pregs':
            f.write("OPTION saveHinv\nOPTION saveHinvOrig\n")
        elif args.mode == 'aireml':
            f.write("OPTION method VCE\nOPTION EM-REML 100\nOPTION use_yams\nOPTION sol se\n")
        elif args.mode == 'blup':
            f.write("OPTION use_yams\nOPTION sol se\n")
            
    print(f"✅ renumf90.par (模式: {args.mode}, 性状数: {num_traits}) 生成完毕！")

def do_patch(args):
    """完成 GS 的最后一步：将计算 H 矩阵切换为直接读取 Hinv.txt"""
    if not os.path.exists(args.target_par):
        print(f"❌ 找不到需要修补的 {args.target_par}")
        sys.exit(1)
        
    with open(args.target_par, 'r') as f: lines = f.readlines()
    with open(args.target_par, 'w') as f:
        i = 0
        while i < len(lines):
            line = lines[i]
            # 找到 animal 随机效应，挂载我们准备好的 Hinv.txt
            if "RANDOM_TYPE" in line and ("add_animal" in lines[i+1] or "animal" in lines[i+1]):
                f.write(line)
                f.write(" user_file\n FILE\n Hinv.txt\n")
                i += 2
                continue
            f.write(line)
            i += 1
    print(f"✅ 修补完成：已将 {args.target_par} 指向 Hinv.txt 矩阵。")

if __name__ == '__main__':
    args = parse_args()
    if args.action == 'build': do_build(args)
    elif args.action == 'patch': do_patch(args)

