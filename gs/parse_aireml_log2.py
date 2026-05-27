#!/usr/bin/env python3
import argparse
import os
import re
import sys

def extract_variances(log_file):
    """
    供外部脚本调用的核心引擎。
    读取 aireml90 日志，返回 (残差方差, {效应号: 遗传方差})
    """
    if not os.path.exists(log_file):
        raise FileNotFoundError(f"找不到日志文件 {log_file}")

    with open(log_file, 'r') as f:
        content = f.read()

    # 1. 匹配残差方差
    res_matches = re.findall(r'Residual variance\(s\).*?\n\s+([0-9\.E\+\-]+)', content, re.MULTILINE | re.DOTALL)
    if not res_matches:
        raise ValueError("未能找到残差方差，aireml90 可能未成功收敛或中途报错。")
    final_residual = res_matches[-1]

    # 2. 匹配所有的遗传/随机效应方差
    gen_matches = re.findall(r'Genetic variance\(s\) for effect\s+(\d+).*?\n\s+([0-9\.E\+\-]+)', content, re.MULTILINE | re.DOTALL)
    final_genetics = {effect: var for effect, var in gen_matches}

    return final_residual, final_genetics

def main():
    """如果是手动执行该脚本，则打印分析报告"""
    parser = argparse.ArgumentParser(description='AIREML90 日志解析器：提取方差并评估遗传力')
    parser.add_argument('-i', '--input_log', required=True, help='aireml90 产生的 log 文件路径')
    parser.add_argument('-o', '--output_txt', help='将结果保存到文本文件 (可选)')
    args = parser.parse_args()

    try:
        res, gens = extract_variances(args.input_log)
    except Exception as e:
        print(f"❌ 解析失败: {e}")
        sys.exit(1)

    output_lines = [
        "==================================================",
        "������ AIREML90 方差组分解析结果 (最终收敛值)",
        "==================================================",
        f"������ 日志文件: {args.input_log}",
        "--------------------------------------------------",
        f"������ 残差方差 (Residual) : {res}"
    ]

    for eff, var in gens.items():
        output_lines.append(f"������ 遗传方差 (Effect {eff}) : {var}")

    output_lines.append("--------------------------------------------------")
    try:
        if len(gens) == 1:
            eff = list(gens.keys())[0]
            h2 = float(gens[eff]) / (float(gens[eff]) + float(res))
            output_lines.append(f"������ 粗略遗传力评估 (h²)   : {h2:.4f}")
    except ValueError:
        pass

    output_lines.append("==================================================")
    
    result_text = "\n".join(output_lines)
    print(result_text)

    if args.output_txt:
        with open(args.output_txt, 'w') as f:
            f.write(result_text + "\n")
        print(f"✅ 报告已保存至: {os.path.abspath(args.output_txt)}")

if __name__ == '__main__':
    main()
