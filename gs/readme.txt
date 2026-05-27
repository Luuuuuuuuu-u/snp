# ssGBLUP 全基因组选择自动化流水线

## 文件说明

| 文件 | 用途 |
|------|------|
| `gs_config.yaml` | **唯一需要编辑的文件**，填写数据路径、列名、性状等 |
| `gs_pipeline.py` | 主控脚本，读取 YAML 驱动三阶段流程 |
| `vcf2blupf90.py` | 你已有的 VCF 转换脚本（无需改动） |

---

## 完整流程

```
VCF 数据
   ↓  [vcf2blupf90.py，自动调用]
yM.txt (基因型矩阵)
   ↓
【阶段1 pregs】  renumf90 → 个体重编号 + H 矩阵预计算
   ↓
【阶段2 aireml】 airemlf90 → AI-REML 方差组分估计
   ↓
【阶段3 blup】   blupf90 → EBV/GEBV 预测 + 结果整理
   ↓
gebv_results.txt（带列名的可读格式）
```

---

## 使用步骤

### 第一步：填写配置文件

打开 `gs_config.yaml`，只需关注以下几项：

```yaml
data:
  phenotype: "./data/pheno.txt"   # 你的表型文件
  pedigree:  "./data/ped.txt"     # 系谱文件
  genotype:  "./data/yM.txt"      # 基因型矩阵

columns:
  animal: "animal_id"             # 个体ID列名
  traits:
    - "milk_yield"                # 修改为你的性状列名
    - "fat_pct"
  fixed_effects:
    - "herd_year"                 # 修改为你的固定效应列名
    - "parity"
```

### 第二步：运行全流程

```bash
python gs_pipeline.py --config gs_config.yaml
```

### 断点续跑（某阶段失败后重跑）

```bash
# 只重跑 aireml 和 blup，跳过已完成的 pregs
python gs_pipeline.py --config gs_config.yaml --stages aireml blup

# 只重跑最终预测
python gs_pipeline.py --config gs_config.yaml --stages blup
```

### 跳过 aireml（使用手动方差组分）

在 `gs_config.yaml` 中：

```yaml
pipeline:
  stages:
    - pregs
    - blup          # 不包含 aireml

  manual_variance:
    use_manual: true
    residual: |
      100.0   10.0
      10.0    50.0
    genetic: |
      80.0    8.0
      8.0     40.0
```

---

## 输出目录结构

```
GS_output/
├── 01_pregs/
│   ├── renumf90.par      # 生成的 par 文件
│   ├── renf90.par        # renumf90 产生的重编号 par
│   ├── renadd*.dat       # 重编号后的数据
│   └── Hinv.txt          # H 逆矩阵
├── 02_aireml/
│   ├── renf90.par
│   ├── aireml.log        # 方差组分估计日志（查收敛情况）
│   └── solutions
├── 03_blup/
│   ├── renf90.par
│   ├── blup.log
│   ├── solutions          # 原始育种值文件
│   └── gebv_results.txt  # ✅ 整理后的 GEBV，带列名，可直接导入 Excel
└── geno_converted/
    └── yM.txt             # 若从 VCF 自动转换则在此
```

---

## 常见问题

**Q: 单性状分析怎么配置？**  
在 `traits` 下只写一个性状名即可，方差矩阵会自动切换为标量。

**Q: 系谱文件格式？**  
三列，空格分隔：`个体ID 父ID 母ID`，缺失用 0 表示。

**Q: 想加母体效应（permanent environment）？**  
取消 `gs_config.yaml` 中 `random_diagonal` 行的注释，填入对应列名。

**Q: aireml 不收敛怎么办？**  
- 检查 `aireml.log` 中的迭代过程
- 适当修改 YAML 中 `EM-REML` 次数（默认100）
- 使用 `manual_variance` 提供更接近真实值的启动方差

