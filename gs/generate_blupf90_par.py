#!/usr/bin/env python3
import argparse
import os

def parse_args():
    parser = argparse.ArgumentParser(description='自动化生成 ssGBLUP (BLUPf90) 所需的 renumf90 参数文件')
    
    # 核心文件参数
    parser.add_argument('-d', '--data', required=True, help='表型数据文件名 (例: data.txt)')
    parser.add_argument('-p', '--ped', required=True, help='系谱文件名 (例: Pedigree.txt)')
    parser.add_argument('-g', '--geno', required=True, help='基因型文件名 (例: yM.txt)')
    
    # 列数配置参数
    parser.add_argument('--trait', type=int, required=True, help='性状在表型文件中的列号 (例: 7)')
    parser.add_argument('--animal', type=int, required=True, help='个体ID在表型文件中的列号 (例: 1)')
    parser.add_argument('--fixed', type=int, nargs='+', required=True, help='固定效应列号，可多个 (例: 3 4)')
    parser.add_argument('--diag', type=int, help='额外的随机效应列号(diagonal)，如永久环境效应 (例: 1)')
    
    # 输出前缀
    parser.add_argument('-o', '--out_dir', default='.', help='参数文件输出目录 (默认: 当前目录)')
    
    return parser.parse_args()

def write_pregsf90_par(args, filepath):
    """生成用于 preGSf90 构建 H 矩阵的参数文件"""
    with open(filepath, 'w') as f:
        f.write(f"DATAFILE\n{args.data}\n")
        f.write(f"TRAITS\n{args.trait}\n")
        f.write(f"FIELDS_PASSED TO OUTPUT\n{args.animal}\n")
        f.write("WEIGHT(S)\n\n")
        f.write("RESIDUAL_VARIANCE\n12345\n")
        
        # 写入固定效应
        for fx in args.fixed:
            f.write(f"EFFECT\n{fx} cross alpha\n")
            
        # 写入加性遗传效应 (动物效应)
        f.write(f"EFFECT\n{args.animal} cross alpha\n")
        f.write("RANDOM\nanimal\n")
        f.write(f"FILE\n{args.ped}\n")
        f.write("FILE_POS\n1 2 3 0 0\n")
        f.write(f"SNP_FILE\n{args.geno}\n")
        f.write("PED_DEPTH\n0\n")
        f.write("(CO)VARIANCES\n54321\n")
        
        # preGSf90 专属 Options
        f.write("OPTION maxsnp 50000000\n")
        f.write("OPTION alpha_size 25\n")
        f.write("OPTION max_string_readline 800\n")
        f.write("OPTION max_field_readline 100\n")
        f.write("OPTION saveHinv\n")
        f.write("OPTION saveHinvOrig\n")
        f.write("OPTION missing -999\n")
        
    print(f"✅ 成功生成 preGSf90 参数文件: {filepath}")

def write_aireml90_par(args, filepath):
    """生成用于 aireml90 估算方差组分的参数文件"""
    with open(filepath, 'w') as f:
        f.write(f"DATAFILE\n{args.data}\n")
        f.write(f"TRAITS\n{args.trait}\n")
        f.write(f"FIELDS_PASSED TO OUTPUT\n{args.animal}\n")
        f.write("WEIGHT(S)\n\n")
        f.write("RESIDUAL_VARIANCE\n12345\n")
        
        # 写入固定效应
        for fx in args.fixed:
            f.write(f"EFFECT\n{fx} cross alpha\n")
            
        # 写入加性遗传效应 (包含基因组)
        f.write(f"EFFECT\n{args.animal} cross alpha\n")
        f.write("RANDOM\nanimal\n")
        f.write(f"FILE\n{args.ped}\n")
        f.write("FILE_POS\n1 2 3 0 0\n")
        f.write(f"SNP_FILE\n{args.geno}\n")
        f.write("PED_DEPTH\n0\n")
        f.write("(CO)VARIANCES\n54321\n")
        
        # 如果存在额外的对角线随机效应 (如永久环境效应)
        if args.diag:
            f.write(f"EFFECT\n{args.diag} cross alpha\n")
            f.write("RANDOM\ndiagonal\n")
            f.write("(CO)VARIANCES\n112233\n")
            
        # aireml90 专属 Options
        f.write("OPTION sol se\n")
        f.write("OPTION use_yams\n")
        f.write("OPTION missing -999\n")
        f.write("OPTION alpha_size 25\n")
        f.write("OPTION max_string_readline 800\n")
        f.write("OPTION max_field_readline 100\n")
        f.write("OPTION maxsnp 50000000\n")
        f.write("OPTION method VCE\n")
        f.write("OPTION EM-REML 100\n")

    print(f"✅ 成功生成 aireml90 参数文件: {filepath}")

def main():
    args = parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    
    pregs_file = os.path.join(args.out_dir, "renumf90_preGSF.par")
    aireml_file = os.path.join(args.out_dir, "renumf90_airemlf90.par")
    
    write_pregsf90_par(args, pregs_file)
    write_aireml90_par(args, aireml_file)

if __name__ == '__main__':
    main()

