#!/usr/bin/env python3
import argparse
import os
import subprocess
import sys

# ==============================================================================
# 全局配置文件路径
CONF_FILE = "/home/lujun/pipeline/snp/v1.0/script/software.conf"
# ==============================================================================

def parse_args():
    parser = argparse.ArgumentParser(description='群体分层: ADMIXTURE 盲搜 -> table.py 转置 -> stack_pipe.R 绘图')

    parser.add_argument('-b', '--bfile', required=True, help='输入的 PLINK 二进制文件前缀 (.bed/.bim/.fam)')
    parser.add_argument('-o', '--outdir', required=True, help='输出目录')
    parser.add_argument('-prefix', '--prefix', default='pop_struct', help='输出文件前缀')
    
    # ������ R 脚本路径设为 None，优先从配置文件读取
    parser.add_argument('-R_script', '--r_script', default="/home/lujun/Draw/Stack/stack_pipe.R", help='高级堆叠图 R 脚本路径 (若不指定则从 software.conf 读取)')
    parser.add_argument('-g', '--group', help='[可选] 分组文件(两列: Sample Group)，用于分面作图')
    
    # K值探索参数
    parser.add_argument('--mink', type=int, default=2, help='最小祖先群体数 K (默认: 2)')
    parser.add_argument('--maxk', type=int, default=9, help='最大祖先群体数 K (默认: 9)')
    parser.add_argument('-t', '--threads', type=int, default=4, help='ADMIXTURE 运行线程数 (默认: 4)')
    parser.add_argument('--no_prune', action='store_true', help='跳过 LD 剪枝')

    parser.add_argument('--run', type=int, choices=[0,1], default=1, help='0=仅生成脚本, 1=直接执行')
    parser.add_argument('-sh', '--bash_script', default='run_admixture.sh', help='生成的Bash脚本名')
    return parser.parse_args()

def load_software_config(conf_path):
    software_paths = {}
    if os.path.exists(conf_path):
        with open(conf_path, 'r', encoding='utf-8') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'): continue
                parts = line.split('\t')
                if len(parts) >= 2: software_paths[parts[0].strip()] = parts[1].strip()
    return software_paths

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    software_paths = load_software_config(CONF_FILE)

    # 1. 从配置文件读取所有依赖路径
    plink_exe = software_paths.get('plink', 'plink')
    admixture_exe = software_paths.get('admixture', 'admixture')
    rscript_exe = software_paths.get('Rscript', 'Rscript')
    table_py = software_paths.get('table.py', 'table.py')
    
    # 自动获取 R 绘图脚本路径
    # 优先顺序：命令行参数 > 配置文件 stack_pipe.R > 默认硬编码路径(作为最后的兜底)
    final_r_script = args.r_script or software_paths.get('stack_pipe.R', '/home/lujun/Draw/Stack/stack_pipe.R')

    if not os.path.exists(final_r_script):
        print(f"⚠️ 警告: 找不到 R 绘图脚本 {final_r_script}，请检查 software.conf 中的 'stack_pipe.R' 配置")

    cmds = []
    current_bfile = args.bfile

    # ==================== Step 1: LD 剪枝 ====================
    if not args.no_prune:
        prune_prefix = os.path.join(args.outdir, f"{args.prefix}_pruned")
        cmds.append({"desc": "Step 1a: LD 剪枝计算", "cmd": [plink_exe, "--bfile", current_bfile, "--indep-pairwise", "50", "10", "0.2", "--out", prune_prefix, "--allow-extra-chr"]})
        cmds.append({"desc": "Step 1b: 提取干净位点", "cmd": [plink_exe, "--bfile", current_bfile, "--extract", f"{prune_prefix}.prune.in", "--make-bed", "--out", f"{prune_prefix}_clean", "--allow-extra-chr"]})
        current_bfile = f"{prune_prefix}_clean"

    # ==================== Step 2: 循环运行 ADMIXTURE ====================
    cv_log_file = os.path.join(args.outdir, f"{args.prefix}_CV_error.log")
    cmds.append({"desc": "初始化交叉验证日志", "cmd": f"> {cv_log_file}", "is_shell": True})

    for k in range(args.mink, args.maxk + 1):
        log_k = os.path.join(args.outdir, f"admixture_K{k}.log")
        # 注意：-j参数与线程数之间不加空格
        cmd_str = f"cd {args.outdir} && {admixture_exe} --cv -j{args.threads} {os.path.abspath(current_bfile)}.bed {k} | tee {log_k} && grep -h 'CV error' {log_k} >> {cv_log_file}"
        cmds.append({"desc": f"Step 2: 探索 K={k} 的祖先群体结构", "cmd": cmd_str, "is_shell": True})

    # ==================== Step 3: 提取最佳 K 值 ====================
    best_k_cmd = (
        f"BEST_K=$(awk '{{print $3, $4}}' {cv_log_file} | sed 's/(K=//g; s/)://g' | sort -nk2 | head -n 1 | awk '{{print $1}}') && "
        f"echo \"=> Best K value with lowest CV error is: $BEST_K\" > {args.outdir}/BEST_K_IS_$BEST_K.txt"
    )
    cmds.append({"desc": "Step 3: 评估最佳 K 值", "cmd": best_k_cmd, "is_shell": True})

    # ==================== Step 4: 调用 table.py 与 stack_pipe ====================
    for k in range(args.mink, args.maxk + 1):
        q_file = os.path.join(args.outdir, f"{os.path.basename(current_bfile)}.{k}.Q")
        fam_file = f"{current_bfile}.fam"
        plot_input = os.path.join(args.outdir, f"{args.prefix}_K{k}_for_plot.txt")
        outpre = os.path.join(args.outdir, f"{args.prefix}_K{k}_barplot")
        
        tmp_ids = os.path.join(args.outdir, f"tmp_ids_K{k}.txt")
        tmp_mat = os.path.join(args.outdir, f"tmp_mat_K{k}.txt")

        # 4a: 利用 table.py trans 转置
        prep_cmd = (
            f"printf 'Ancestry' > {tmp_mat} && "
            f"for i in $(seq 1 {k}); do printf '\\tPop%s' \"$i\" >> {tmp_mat}; done && "
            f"printf '\\n' >> {tmp_mat} && "
            f"awk '{{print $2}}' {fam_file} > {tmp_ids} && "
            # ������ 核心修复：用 awk 把 .Q 文件的空格强制转换为 Tab，然后再 paste
            f"awk -v OFS='\\t' '{{$1=$1; print}}' {q_file} | paste {tmp_ids} - >> {tmp_mat} && "
            f"python3 {table_py} trans {tmp_mat} > {plot_input} && "
            f"rm -f {tmp_ids} {tmp_mat}"
        )

        cmds.append({"desc": f"Step 4a [K={k}]: 使用 table.py trans 转置矩阵", "cmd": prep_cmd, "is_shell": True})
        
        # 4b: 调用 Rscript 和 R 脚本
        # 这里使用了 final_r_script，确保它是 .R 后缀且路径正确
        r_cmd = [rscript_exe, final_r_script, "-i", plot_input, "-o", outpre, "-t", "fill", "--ylab", "'Ancestry Fraction'", "-m", f"'Population Structure (K={k})'"]
        if args.group:
            r_cmd.extend(["-g", args.group])
            
        cmds.append({"desc": f"Step 4b [K={k}]: 调用 R 脚本绘制分层图", "cmd": r_cmd})

    # ==========================================================

    if args.run == 0:
        with open(args.bash_script, 'w', encoding='utf-8') as f:
            f.write("#!/bin/bash\nset -e\n\n")
            for step in cmds:
                f.write(f"echo \"=> {step['desc']}\"\n")
                if step.get("is_shell"): 
                    f.write(step['cmd'] + "\n\n")
                else: 
                    # 确保生成的命令字符串中，路径和参数被正确引用
                    f.write(" ".join([f'"{p}"' if " " in p else p for p in step['cmd']]) + "\n\n")
        os.chmod(args.bash_script, 0o755)
        print(f"✅ 生成完毕： {args.bash_script}")
    else:
        for step in cmds:
            print(f"\n=> {step['desc']}")
            if step.get("is_shell"): subprocess.run(step['cmd'], shell=True, check=True)
            else: subprocess.run(step['cmd'], check=True)
        print(f"\n✅ 分析完成。结果保存在: {args.outdir}")

if __name__ == '__main__':
    main()

