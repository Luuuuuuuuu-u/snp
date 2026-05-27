#!/usr/bin/env python3
import argparse
import json
import pandas as pd
import os

def parse_args():
    parser = argparse.ArgumentParser(description='质控统计生成')
    parser.add_argument('-i', '--input_dir', required=True, help='输入目录，包含fastp的JSON文件')
    parser.add_argument('-s', '--sample_file', required=True, help='样本列表文件')
    parser.add_argument('-g', '--group_file', help='分组文件（可选）')
    parser.add_argument('-o', '--output', default='qc_stats', help='输出文件前缀')
    return parser.parse_args()

def load_groups(group_file):
    """加载分组信息"""
    if not group_file or not os.path.exists(group_file):
        return None
    
    groups = {}
    with open(group_file, 'r') as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                parts = line.split()
                if len(parts) >= 2:
                    groups[parts[0]] = parts[1]
    return groups

def format_percentage(value, total):
    """格式化百分比输出，包括数值和百分比"""
    if total > 0:
        percentage = (value / total) * 100
        return f"{value} ({percentage:.2f}%)"
    return f"{value} (0.00%)"

def format_percentage_only(rate):
    """仅格式化百分比输出"""
    return f"{rate * 100:.2f}%"

def main():
    args = parse_args()
    
    # 读取样本列表
    samples = []
    with open(args.sample_file, 'r') as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                samples.append(line)
    
    # 读取分组信息
    groups = load_groups(args.group_file)
    
    # 初始化两个输出文件的数据
    reads_info_data = []
    filter_stat_data = []
    
    for sample in samples:
        json_file = os.path.join(args.input_dir, f"{sample}.json")
        if not os.path.exists(json_file):
            print(f"警告：跳过样本 {sample} - JSON文件不存在: {json_file}")
            continue
            
        try:
            with open(json_file) as f:
                data = json.load(f)
                
                # 提取reads_info所需的数据
                before = data['summary']['before_filtering']
                after = data['summary']['after_filtering']
                
                # 处理N率，有些版本可能没有n_rate字段
                bf_n_rate = before.get('n_rate', 0)
                af_n_rate = after.get('n_rate', 0)
                
                reads_info_row = {
                    "Sample": sample,
                    "RawData(bp)": before['total_bases'],
                    "BF_Q20(%)": format_percentage(int(before['total_bases'] * before['q20_rate']), before['total_bases']),
                    "BF_Q30(%)": format_percentage(int(before['total_bases'] * before['q30_rate']), before['total_bases']),
                    "BF_N(%)": format_percentage(int(before['total_bases'] * bf_n_rate), before['total_bases']),
                    "BF_GC(%)": format_percentage(int(before['total_bases'] * before['gc_content']), before['total_bases']),
                    "CleanData(bp)": after['total_bases'],
                    "AF_Q20(%)": format_percentage(int(after['total_bases'] * after['q20_rate']), after['total_bases']),
                    "AF_Q30(%)": format_percentage(int(after['total_bases'] * after['q30_rate']), after['total_bases']),
                    "AF_N(%)": format_percentage(int(after['total_bases'] * af_n_rate), after['total_bases']),
                    "AF_GC(%)": format_percentage(int(after['total_bases'] * after['gc_content']), after['total_bases'])
                }
                reads_info_data.append(reads_info_row)
                
                # 提取filter_stat所需的数据
                filtering = data.get('filtering_result', {})
                total_reads = before['total_reads']
                clean_reads = after['total_reads']
                
                # 获取各种过滤原因的reads数
                adapter_trimmed = filtering.get('adapter_trimmed_reads', 0)
                low_quality = filtering.get('low_quality_reads', 0)
                polyx_trimmed = filtering.get('polyx_trimmed_reads', 0)
                too_many_n = filtering.get('too_many_N_reads', 0)
                
                filter_stat_row = {
                    "Sample": sample,
                    "RawDatas": total_reads,
                    "CleanData(%)": format_percentage(clean_reads, total_reads),
                    "Adapter(%)": format_percentage(adapter_trimmed, total_reads),
                    "LowQuality(%)": format_percentage(low_quality, total_reads),
                    "polyA(%)": format_percentage(polyx_trimmed, total_reads),
                    "N(%)": format_percentage(too_many_n, total_reads)
                }
                filter_stat_data.append(filter_stat_row)
                
        except Exception as e:
            print(f"警告：跳过样本 {sample} - {str(e)}")
    
    # 创建DataFrame并保存为TSV文件
    reads_info_df = pd.DataFrame(reads_info_data)
    filter_stat_df = pd.DataFrame(filter_stat_data)
    
    # 保存reads_info文件
    reads_info_file = f"{args.output}.reads_info.xls"
    reads_info_df.to_csv(reads_info_file, sep='\t', index=False)
    print(f"已生成reads_info文件: {reads_info_file}")
    
    # 保存filter_stat文件
    filter_stat_file = f"{args.output}.filter_stat.xls"
    filter_stat_df.to_csv(filter_stat_file, sep='\t', index=False)
    print(f"已生成filter_stat文件: {filter_stat_file}")
    
    # 如果有分组信息，生成分组统计
    if groups:
        # 为每个样本添加分组信息
        reads_info_df['Group'] = reads_info_df['Sample'].map(groups)
        filter_stat_df['Group'] = filter_stat_df['Sample'].map(groups)
        
        # 分组统计reads_info
        group_reads_info = reads_info_df.groupby('Group').agg({
            'RawData(bp)': 'sum',
            'CleanData(bp)': 'sum'
        }).reset_index()
        
        # 计算分组平均值
        for col in ['BF_Q20(%)', 'BF_Q30(%)', 'BF_N(%)', 'BF_GC(%)', 'AF_Q20(%)', 'AF_Q30(%)', 'AF_N(%)', 'AF_GC(%)']:
            # 提取数值部分并计算平均值
            group_reads_info[col] = reads_info_df.groupby('Group')[col].apply(
                lambda x: format_percentage(
                    sum(pd.to_numeric(x.str.split().str[0], errors='coerce')),
                    group_reads_info.loc[x.name, 'RawData(bp)'] if x.name in group_reads_info.index else 1
                )
            ).reset_index(drop=True)
        
        # 保存分组统计
        group_reads_info_file = f"{args.output}.group_reads_info.xls"
        group_reads_info.to_csv(group_reads_info_file, sep='\t', index=False)
        print(f"已生成分组reads_info文件: {group_reads_info_file}")
        
        # 分组统计filter_stat
        group_filter_stat = filter_stat_df.groupby('Group').agg({
            'RawDatas': 'sum'
        }).reset_index()
        
        # 计算其他字段的平均值（需要解析数值部分）
        for col in ['CleanData(%)', 'Adapter(%)', 'LowQuality(%)', 'polyA(%)', 'N(%)']:
            # 提取数值部分并计算总和
            group_filter_stat[col] = filter_stat_df.groupby('Group')[col].apply(
                lambda x: format_percentage(
                    sum(pd.to_numeric(x.str.split().str[0], errors='coerce')),
                    group_filter_stat.loc[x.name, 'RawDatas'] if x.name in group_filter_stat.index else 1
                )
            ).reset_index(drop=True)
        
        # 保存分组统计
        group_filter_stat_file = f"{args.output}.group_filter_stat.xls"
        group_filter_stat.to_csv(group_filter_stat_file, sep='\t', index=False)
        print(f"已生成分组filter_stat文件: {group_filter_stat_file}")

if __name__ == '__main__':
    main()
