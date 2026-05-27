#!/usr/bin/env python3
import sys
import os

if len(sys.argv) < 2:
    print("❌ 缺少 log 文件名")
    sys.exit(1)

log_file = sys.argv[1]

# 用来存放提取到的矩阵行
res_matrix_lines = []
gen_matrix_lines = []

try:
    with open(log_file, 'r') as f:
        lines = f.readlines()

    # 倒序遍历日志，只抓取最后一次迭代（收敛）的结果
    i = len(lines) - 1
    while i >= 0:
        line = lines[i]
        
        # 抓取残差方差矩阵
        if "Residual variance(s)" in line and not res_matrix_lines:
            j = i + 1
            # 只要下一行全是数字、小数点或负号，就认为是矩阵的一行
            while j < len(lines) and lines[j].strip() and all(c in "0123456789.-+E e" for c in lines[j].strip()):
                res_matrix_lines.append(lines[j].strip())
                j += 1
                
        # 抓取遗传方差矩阵
        if "Genetic variance(s) for effect" in line and not gen_matrix_lines:
            j = i + 1
            while j < len(lines) and lines[j].strip() and all(c in "0123456789.-+E e" for c in lines[j].strip()):
                gen_matrix_lines.append(lines[j].strip())
                j += 1
                
        # 如果两个都抓到了，就可以提前结束倒序遍历了
        if res_matrix_lines and gen_matrix_lines:
            break
        i -= 1

    if not res_matrix_lines or not gen_matrix_lines:
        print("❌ 日志解析失败，可能未收敛或格式不支持")
        sys.exit(1)

    # 将矩阵原封不动地写入独立文件，防止 Bash 换行符丢失问题
    with open("final_res.txt", 'w') as f:
        f.write("\n".join(res_matrix_lines) + "\n")
    with open("final_gen.txt", 'w') as f:
        f.write("\n".join(gen_matrix_lines) + "\n")

    print(f"✅ 矩阵提取成功！已生成 final_res.txt 和 final_gen.txt")

except Exception as e:
    print(f"❌ 解析错误: {e}")
    sys.exit(1)

