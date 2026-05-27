#!/bin/bash
set -e

echo "=> Step 1a: LD 剪枝计算"
plink --bfile /home/lujun/pipeline/snp/v1.0/script/gwas/hapmap3 --indep-pairwise 50 10 0.2 --out /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned --allow-extra-chr

echo "=> Step 1b: 提取干净位点"
plink --bfile /home/lujun/pipeline/snp/v1.0/script/gwas/hapmap3 --extract /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned.prune.in --make-bed --out /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean --allow-extra-chr

echo "=> 初始化交叉验证日志"
> /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_CV_error.log

echo "=> Step 2: 探索 K=2 的祖先群体结构"
cd /home/lujun/pipeline/snp/v1.0/script/gwas/output && admixture --cv -j4 /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.bed 2 | tee /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K2.log && grep -h 'CV error' /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K2.log >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_CV_error.log

echo "=> Step 2: 探索 K=3 的祖先群体结构"
cd /home/lujun/pipeline/snp/v1.0/script/gwas/output && admixture --cv -j4 /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.bed 3 | tee /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K3.log && grep -h 'CV error' /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K3.log >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_CV_error.log

echo "=> Step 2: 探索 K=4 的祖先群体结构"
cd /home/lujun/pipeline/snp/v1.0/script/gwas/output && admixture --cv -j4 /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.bed 4 | tee /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K4.log && grep -h 'CV error' /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K4.log >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_CV_error.log

echo "=> Step 2: 探索 K=5 的祖先群体结构"
cd /home/lujun/pipeline/snp/v1.0/script/gwas/output && admixture --cv -j4 /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.bed 5 | tee /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K5.log && grep -h 'CV error' /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K5.log >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_CV_error.log

echo "=> Step 2: 探索 K=6 的祖先群体结构"
cd /home/lujun/pipeline/snp/v1.0/script/gwas/output && admixture --cv -j4 /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.bed 6 | tee /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K6.log && grep -h 'CV error' /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K6.log >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_CV_error.log

echo "=> Step 2: 探索 K=7 的祖先群体结构"
cd /home/lujun/pipeline/snp/v1.0/script/gwas/output && admixture --cv -j4 /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.bed 7 | tee /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K7.log && grep -h 'CV error' /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K7.log >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_CV_error.log

echo "=> Step 2: 探索 K=8 的祖先群体结构"
cd /home/lujun/pipeline/snp/v1.0/script/gwas/output && admixture --cv -j4 /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.bed 8 | tee /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K8.log && grep -h 'CV error' /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K8.log >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_CV_error.log

echo "=> Step 2: 探索 K=9 的祖先群体结构"
cd /home/lujun/pipeline/snp/v1.0/script/gwas/output && admixture --cv -j4 /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.bed 9 | tee /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K9.log && grep -h 'CV error' /home/lujun/pipeline/snp/v1.0/script/gwas/output/admixture_K9.log >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_CV_error.log

echo "=> Step 3: 评估最佳 K 值"
BEST_K=$(awk '{print $3, $4}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_CV_error.log | sed 's/(K=//g; s/)://g' | sort -nk2 | head -n 1 | awk '{print $1}') && echo "=> Best K value with lowest CV error is: $BEST_K" > /home/lujun/pipeline/snp/v1.0/script/gwas/output/BEST_K_IS_$BEST_K.txt

echo "=> Step 4a [K=2]: 使用 table.py trans 转置矩阵"
printf 'Ancestry' > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K2.txt && for i in $(seq 1 2); do printf '\tPop%s' "$i" >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K2.txt; done && printf '\n' >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K2.txt && awk '{print $2}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.fam > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K2.txt && awk -v OFS='\t' '{$1=$1; print}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.2.Q | paste /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K2.txt - >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K2.txt && python3 /home/lujun/Toolkits/table.py trans /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K2.txt > /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K2_for_plot.txt && rm -f /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K2.txt /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K2.txt

echo "=> Step 4b [K=2]: 调用 R 脚本绘制分层图"
Rscript-4.5.3 /home/lujun/Draw/Stack/stack_pipe.R -i /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K2_for_plot.txt -o /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K2_barplot -t fill --ylab "'Ancestry Fraction'" -m "'Population Structure (K=2)'"

echo "=> Step 4a [K=3]: 使用 table.py trans 转置矩阵"
printf 'Ancestry' > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K3.txt && for i in $(seq 1 3); do printf '\tPop%s' "$i" >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K3.txt; done && printf '\n' >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K3.txt && awk '{print $2}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.fam > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K3.txt && awk -v OFS='\t' '{$1=$1; print}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.3.Q | paste /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K3.txt - >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K3.txt && python3 /home/lujun/Toolkits/table.py trans /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K3.txt > /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K3_for_plot.txt && rm -f /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K3.txt /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K3.txt

echo "=> Step 4b [K=3]: 调用 R 脚本绘制分层图"
Rscript-4.5.3 /home/lujun/Draw/Stack/stack_pipe.R -i /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K3_for_plot.txt -o /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K3_barplot -t fill --ylab "'Ancestry Fraction'" -m "'Population Structure (K=3)'"

echo "=> Step 4a [K=4]: 使用 table.py trans 转置矩阵"
printf 'Ancestry' > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K4.txt && for i in $(seq 1 4); do printf '\tPop%s' "$i" >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K4.txt; done && printf '\n' >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K4.txt && awk '{print $2}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.fam > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K4.txt && awk -v OFS='\t' '{$1=$1; print}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.4.Q | paste /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K4.txt - >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K4.txt && python3 /home/lujun/Toolkits/table.py trans /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K4.txt > /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K4_for_plot.txt && rm -f /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K4.txt /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K4.txt

echo "=> Step 4b [K=4]: 调用 R 脚本绘制分层图"
Rscript-4.5.3 /home/lujun/Draw/Stack/stack_pipe.R -i /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K4_for_plot.txt -o /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K4_barplot -t fill --ylab "'Ancestry Fraction'" -m "'Population Structure (K=4)'"

echo "=> Step 4a [K=5]: 使用 table.py trans 转置矩阵"
printf 'Ancestry' > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K5.txt && for i in $(seq 1 5); do printf '\tPop%s' "$i" >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K5.txt; done && printf '\n' >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K5.txt && awk '{print $2}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.fam > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K5.txt && awk -v OFS='\t' '{$1=$1; print}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.5.Q | paste /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K5.txt - >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K5.txt && python3 /home/lujun/Toolkits/table.py trans /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K5.txt > /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K5_for_plot.txt && rm -f /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K5.txt /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K5.txt

echo "=> Step 4b [K=5]: 调用 R 脚本绘制分层图"
Rscript-4.5.3 /home/lujun/Draw/Stack/stack_pipe.R -i /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K5_for_plot.txt -o /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K5_barplot -t fill --ylab "'Ancestry Fraction'" -m "'Population Structure (K=5)'"

echo "=> Step 4a [K=6]: 使用 table.py trans 转置矩阵"
printf 'Ancestry' > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K6.txt && for i in $(seq 1 6); do printf '\tPop%s' "$i" >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K6.txt; done && printf '\n' >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K6.txt && awk '{print $2}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.fam > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K6.txt && awk -v OFS='\t' '{$1=$1; print}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.6.Q | paste /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K6.txt - >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K6.txt && python3 /home/lujun/Toolkits/table.py trans /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K6.txt > /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K6_for_plot.txt && rm -f /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K6.txt /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K6.txt

echo "=> Step 4b [K=6]: 调用 R 脚本绘制分层图"
Rscript-4.5.3 /home/lujun/Draw/Stack/stack_pipe.R -i /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K6_for_plot.txt -o /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K6_barplot -t fill --ylab "'Ancestry Fraction'" -m "'Population Structure (K=6)'"

echo "=> Step 4a [K=7]: 使用 table.py trans 转置矩阵"
printf 'Ancestry' > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K7.txt && for i in $(seq 1 7); do printf '\tPop%s' "$i" >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K7.txt; done && printf '\n' >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K7.txt && awk '{print $2}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.fam > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K7.txt && awk -v OFS='\t' '{$1=$1; print}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.7.Q | paste /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K7.txt - >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K7.txt && python3 /home/lujun/Toolkits/table.py trans /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K7.txt > /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K7_for_plot.txt && rm -f /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K7.txt /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K7.txt

echo "=> Step 4b [K=7]: 调用 R 脚本绘制分层图"
Rscript-4.5.3 /home/lujun/Draw/Stack/stack_pipe.R -i /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K7_for_plot.txt -o /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K7_barplot -t fill --ylab "'Ancestry Fraction'" -m "'Population Structure (K=7)'"

echo "=> Step 4a [K=8]: 使用 table.py trans 转置矩阵"
printf 'Ancestry' > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K8.txt && for i in $(seq 1 8); do printf '\tPop%s' "$i" >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K8.txt; done && printf '\n' >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K8.txt && awk '{print $2}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.fam > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K8.txt && awk -v OFS='\t' '{$1=$1; print}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.8.Q | paste /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K8.txt - >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K8.txt && python3 /home/lujun/Toolkits/table.py trans /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K8.txt > /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K8_for_plot.txt && rm -f /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K8.txt /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K8.txt

echo "=> Step 4b [K=8]: 调用 R 脚本绘制分层图"
Rscript-4.5.3 /home/lujun/Draw/Stack/stack_pipe.R -i /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K8_for_plot.txt -o /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K8_barplot -t fill --ylab "'Ancestry Fraction'" -m "'Population Structure (K=8)'"

echo "=> Step 4a [K=9]: 使用 table.py trans 转置矩阵"
printf 'Ancestry' > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K9.txt && for i in $(seq 1 9); do printf '\tPop%s' "$i" >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K9.txt; done && printf '\n' >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K9.txt && awk '{print $2}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.fam > /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K9.txt && awk -v OFS='\t' '{$1=$1; print}' /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_pruned_clean.9.Q | paste /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K9.txt - >> /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K9.txt && python3 /home/lujun/Toolkits/table.py trans /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K9.txt > /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K9_for_plot.txt && rm -f /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_ids_K9.txt /home/lujun/pipeline/snp/v1.0/script/gwas/output/tmp_mat_K9.txt

echo "=> Step 4b [K=9]: 调用 R 脚本绘制分层图"
Rscript-4.5.3 /home/lujun/Draw/Stack/stack_pipe.R -i /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K9_for_plot.txt -o /home/lujun/pipeline/snp/v1.0/script/gwas/output/pop_struct_K9_barplot -t fill --ylab "'Ancestry Fraction'" -m "'Population Structure (K=9)'"

