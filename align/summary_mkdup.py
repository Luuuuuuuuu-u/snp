#!/usr/bin/env python3
import argparse
import os
import sys
from glob import glob

def parse_args():
    parser = argparse.ArgumentParser(description='质控统计: 批量提取 GATK MarkDuplicates 的核心指标')
    parser.add_argument('-i', '--input_dir', required=True, help='输入目录 (存放 .mkdup_metrics.txt 的目录)')
    parser.add_argument('-s', '--sample_file', required=True, help='样本列表文件')
    parser.add_argument('-o', '--output_file', default='mkdup_qc_summary.tsv', help='输出的汇总表格名 (默认: mkdup_qc_summary.tsv)')
    
    # 质控阈值设置
    parser.add_argument('-t', '--threshold', type=float, default=0.30, 
                        help='重复率报警阈值 (默认: 0.30，即 30%)')
    return parser.parse_args()

def find_metrics_file(sample, input_dir):
    """查找样本对应的 metrics 文件"""
    patterns = [
        f"{sample}.mkdup_metrics.txt",
        f"{sample}_*.mkdup_metrics.txt"
    ]
    for pattern in patterns:
        files = glob(os.path.join(input_dir, pattern))
        if files:
            return sorted(files)[0]
    return None

def parse_picard_metrics(filepath):
    """
    解析 Picard/GATK 标准的 metrics 文件
    返回一个包含核心指标的字典
    """
    metrics = {}
    try:
        with open(filepath, 'r') as f:
            lines = f.readlines()
            
        for i, line in enumerate(lines):
            # 寻找数据表格的起始标志
            if line.startswith("## METRICS CLASS") and "DuplicationMetrics" in line:
                # 标志行的下一行是表头 (Headers)
                if i + 1 < len(lines):
                    headers = lines[i+1].strip().split('\t')
                # 再下一行是具体数值 (Values)
                if i + 2 < len(lines):
                    values = lines[i+2].strip().split('\t')
                    
                    # 将表头和数值打包成字典
                    for h, v in zip(headers, values):
                        metrics[h] = v
                break
    except Exception as e:
        print(f"解析文件 {filepath} 失败: {e}", file=sys.stderr)
        
    return metrics

def main():
    args = parse_args()
    
    if not os.path.exists(args.input_dir):
        print(f"错误: 输入目录 '{args.input_dir}' 不存在！", file=sys.stderr)
        sys.exit(1)

    with open(args.sample_file) as f:
        samples = [s.strip() for s in f if s.strip()]

    summary_data = []
    
    print("\n" + "="*80)
    print(f"{'样本名称':<15} | {'总测序对数 (Pairs)':<18} | {'重复率 (Dup %)':<15} | {'评估文库大小':<15} | {'状态'}")
    print("-" * 80)

    for sample in samples:
        metrics_file = find_metrics_file(sample, args.input_dir)
        if not metrics_file:
            print(f"{sample:<15} | {'[找不到 metrics 文件]':<60}")
            continue
            
        data = parse_picard_metrics(metrics_file)
        
        if not data:
            print(f"{sample:<15} | {'[文件解析为空或格式错误]':<60}")
            continue

        # 提取核心数据
        # 使用 dict.get() 防止某些极端情况下字段缺失
        read_pairs = int(data.get('READ_PAIRS_EXAMINED', 0))
        dup_rate = float(data.get('PERCENT_DUPLICATION', 0))
        lib_size = data.get('ESTIMATED_LIBRARY_SIZE', 'Unknown')
        
        # 格式化输出
        formatted_dup_rate = f"{dup_rate * 100:.2f}%"
        status = "✅ PASS"
        
        if dup_rate > args.threshold:
            status = f"❌ WARN (> {args.threshold*100:.0f}%)"

        print(f"{sample:<15} | {read_pairs:<18,} | {formatted_dup_rate:<15} | {lib_size:<15} | {status}")
        
        # 存入列表准备写入文件
        summary_data.append({
            'Sample': sample,
            'Read_Pairs_Examined': read_pairs,
            'Unmapped_Reads': data.get('UNMAPPED_READS', 0),
            'Read_Pair_Duplicates': data.get('READ_PAIR_DUPLICATES', 0),
            'Percent_Duplication': dup_rate,
            'Estimated_Library_Size': lib_size
        })

    print("="*80 + "\n")

    # 写入汇总 TSV 文件
    out_file = args.output_file
    with open(out_file, 'w') as f:
        # 写入表头
        f.write("Sample\tRead_Pairs_Examined\tUnmapped_Reads\tRead_Pair_Duplicates\tPercent_Duplication\tEstimated_Library_Size\n")
        for row in summary_data:
            f.write(f"{row['Sample']}\t{row['Read_Pairs_Examined']}\t{row['Unmapped_Reads']}\t"
                    f"{row['Read_Pair_Duplicates']}\t{row['Percent_Duplication']}\t{row['Estimated_Library_Size']}\n")
            
    print(f"质控统计完毕！汇总表格已保存至: {out_file} (可直接用 Excel 打开)")

if __name__ == '__main__':
    main()

