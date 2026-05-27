#!/usr/bin/env python3
import argparse
import os
import re
import sys

def parse_args():
    parser = argparse.ArgumentParser(description='AIREML90 日志专属解析器：一键提取最终方差并评估遗传力')
    parser.add_argument('-i', '--input_log', required=True, help='aireml90 运行产生的 log 文件路径 (例: aireml.log)')
    parser.add_argument('-o', '--output_txt', help='将提取结果保存到文本文件 (可选)')
    return parser.parse_args()

def main():
    args = parse_args()

    if not os.path.exists(args.input_log):
        print(f"❌ 错误: 找不到日志文件 {args.input_log}")
        sys.exit(1)

    with open(args.input_log, 'r') as f:
        content = f.read()

    # ==========================================
    # 核心正则匹配逻辑：只认最后一次迭代的数值
    # ==========================================
    
    # 1. 匹配残差方差
    res_matches = re.findall(r'Residual variance\(s\).*?\n\s+([0-9\.E\+\-]+)', content, re.MULTILINE | re.DOTALL)
    if not res_matches:
        print("❌ 未能找到残差方差，请检查 aireml90 是否因数据错误而提前崩溃。")
        sys.exit(1)
    final_residual = res_matches[-1]

    # 2. 匹配所有的遗传/随机效应方差
    gen_matches = re.findall(r'Genetic variance\(s\) for effect\s+(\d+).*?\n\s+([0-9\.E\+\-]+)', content, re.MULTILINE | re.DOTALL)
    final_genetics = {}
    for effect, var in gen_matches:
        # 字典会自动被最后一次迭代的值覆盖
        final_genetics[effect] = var

    # ==========================================
    # 结果格式化与遗传力计算
    # ==========================================
    output_lines = []
    output_lines.append("==================================================")
    output_lines.append("������ AIREML90 方差组分解析结果 (最终收敛值)")
    output_lines.append("==================================================")
    output_lines.append(f"������ 分析的日志文件: {args.input_log}")
    output_lines.append("--------------------------------------------------")
    output_lines.append(f"������ 残差方差 (Residual Variance) : {final_residual}")

    for eff, var in final_genetics.items():
        output_lines.append(f"������ 遗传方差 (Genetic Variance)  : {var}  (对应模型 Effect {eff})")

    # ������ 彩蛋：自动计算粗略遗传力 h²
    output_lines.append("--------------------------------------------------")
    try:
        if len(final_genetics) == 1:
            # 只有一个随机效应时，通常这就是加性基因效应 (Va)
            eff = list(final_genetics.keys())[0]
            vg = float(final_genetics[eff])
            ve = float(final_residual)
            h2 = vg / (vg + ve)
            output_lines.append(f"������ 粗略遗传力评估 (h²)         : {h2:.4f}")
            if h2 < 0.05:
                output_lines.append("   (注: 遗传力极低，该性状受环境影响极大或数据存在噪音)")
            elif h2 > 0.6:
                output_lines.append("   (注: 遗传力极高，请确认模型是否遗漏了重要的固定效应)")
                
        elif len(final_genetics) > 1:
            output_lines.append("������ 提示: 检测到模型包含多个随机效应(如母体效应、永久环境效应等)。")
            output_lines.append("         请根据具体模型的公式手动计算总遗传力(h²)。")
    except ValueError:
         output_lines.append("⚠️ 无法计算遗传力：解析到的方差数值格式异常。")

    output_lines.append("==================================================")

    # 打印到屏幕
    result_text = "\n".join(output_lines)
    print(result_text)

    # 如果用户指定了 -o，则将干净的报告输出到文件
    if args.output_txt:
        with open(args.output_txt, 'w') as f:
            f.write(result_text + "\n")
        print(f"\n✅ 分析报告已保存至: {os.path.abspath(args.output_txt)}")

if __name__ == '__main__':
    main()

