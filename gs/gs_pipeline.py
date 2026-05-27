#!/usr/bin/env python3
"""
gs_pipeline.py — ssGBLUP 全基因组选择一键流水线
用法: python gs_pipeline.py --config gs_config.yaml [--stages pregs aireml blup]
"""
from __future__ import annotations  # 兼容 Python 3.9 及以下的类型注解语法

import argparse
import logging
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

# ──────────────────────────────────────────────
# 日志初始化
# ──────────────────────────────────────────────
def setup_logger(level_str: str) -> logging.Logger:
    level = getattr(logging, level_str.upper(), logging.INFO)
    fmt = "%(asctime)s [%(levelname)s] %(message)s"
    logging.basicConfig(format=fmt, datefmt="%H:%M:%S", level=level)
    return logging.getLogger("GS_Pipeline")


# ──────────────────────────────────────────────
# 软件路径解析
# ──────────────────────────────────────────────
def load_software(cfg: dict) -> dict:
    """优先从 software.conf 读取，回落到 fallback_paths"""
    paths = {}
    conf_file = cfg["software"].get("conf_file", "")
    if conf_file and os.path.exists(conf_file):
        with open(conf_file) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) >= 2:
                    paths[parts[0].strip()] = parts[1].strip()

    # 补充 fallback
    for name, path in cfg["software"].get("fallback_paths", {}).items():
        if name not in paths:
            paths[name] = path

    return paths


# ──────────────────────────────────────────────
# 列名 → 列号解析
# ──────────────────────────────────────────────
def resolve_col(data_file: str, col_id, log: logging.Logger) -> int:
    col_id = str(col_id)
    if col_id.isdigit():
        return int(col_id)
    with open(data_file) as f:
        header = f.readline().strip().split()
    if col_id in header:
        return header.index(col_id) + 1
    log.error(f"表头中找不到列 '{col_id}'，可用列: {header}")
    sys.exit(1)


# ──────────────────────────────────────────────
# 方差矩阵生成
# ──────────────────────────────────────────────
def get_variance_matrix(num_traits: int, text_block: str | None, diag_val: str) -> str:
    """
    优先使用 YAML 中提供的矩阵文本块；
    否则自动生成数学合法的启动矩阵。
    """
    if text_block and text_block.strip():
        return text_block.strip()
    if num_traits == 1:
        return diag_val
    matrix = []
    for r in range(num_traits):
        row = [diag_val if r == c else "0.1" for c in range(num_traits)]
        matrix.append(" ".join(row))
    return "\n".join(matrix)


# ──────────────────────────────────────────────
# VCF → yM.txt（可选，若 yM.txt 已存在则跳过）
# ──────────────────────────────────────────────
def maybe_convert_vcf(cfg: dict, sw: dict, work_dir: Path, log: logging.Logger):
    geno_file = cfg["data"].get("genotype", "")
    raw_vcf   = cfg["data"].get("raw_vcf", "")

    if geno_file and os.path.exists(geno_file):
        log.info(f"基因型文件已存在，跳过VCF转换: {geno_file}")
        return

    if not raw_vcf or not os.path.exists(raw_vcf):
        log.error("既没有 yM.txt，也没有指定 raw_vcf，无法继续。")
        sys.exit(1)

    log.info("检测到 yM.txt 不存在，自动调用 vcf2blupf90.py 进行转换…")
    out_dir = work_dir / "geno_converted"
    chr_set = cfg["project"].get("species_chr", 29)
    plink   = sw.get("plink", "plink")

    cmd = (
        f"python vcf2blupf90.py "
        f"-i {raw_vcf} "
        f"-o {out_dir} "
        f"--chr_set {chr_set} "
        f"--run 1"
    )
    _run(cmd, "VCF → yM.txt 转换", log)

    # 更新 cfg 中的路径
    cfg["data"]["genotype"] = str(out_dir / "yM.txt")


# ──────────────────────────────────────────────
# 核心：生成 renumf90.par
# ──────────────────────────────────────────────
def build_par(cfg: dict, stage: str, work_dir: Path, log: logging.Logger,
              res_text: str | None = None, gen_text: str | None = None):
    """
    根据 YAML 配置和当前阶段生成对应的 renumf90.par 文件。
    stage: 'pregs' | 'aireml' | 'blup'
    """
    data_file = cfg["data"]["phenotype"]
    ped_file  = cfg["data"]["pedigree"]
    geno_file = cfg["data"]["genotype"]
    cols_cfg  = cfg["columns"]
    opts      = cfg.get("blupf90_options", {})
    num_traits = len(cols_cfg["traits"])

    # 列号解析
    animal_col = resolve_col(data_file, cols_cfg["animal"], log)
    trait_cols = [str(resolve_col(data_file, t, log)) for t in cols_cfg["traits"]]
    fixed_cols = [resolve_col(data_file, fx, log) for fx in cols_cfg["fixed_effects"]]
    diag_col   = None
    if cols_cfg.get("random_diagonal"):
        diag_col = resolve_col(data_file, cols_cfg["random_diagonal"], log)

    # 方差矩阵（阶段1/2用启动值，阶段3用估计值）
    if stage in ("pregs", "aireml") or (res_text is None and gen_text is None):
        res_str = get_variance_matrix(num_traits, None, "100.0")
        gen_str = get_variance_matrix(num_traits, None, "50.0")
    else:
        res_str = get_variance_matrix(num_traits, res_text, "100.0")
        gen_str = get_variance_matrix(num_traits, gen_text, "50.0")

    # ssGBLUP H矩阵参数
    alpha_h = opts.get("alpha_h", 0.95)
    beta_h  = opts.get("beta_h",  0.05)
    tau     = opts.get("tau",     1.0)
    omega   = opts.get("omega",   1.0)

    par_path = work_dir / "renumf90.par"
    with open(par_path, "w") as f:
        # ── 数据定义 ──────────────────────────────
        f.write(f"DATAFILE\n{data_file}\n")
        f.write(f"TRAITS\n{' '.join(trait_cols)}\n")
        f.write(f"FIELDS_PASSED TO OUTPUT\n{animal_col}\n")
        f.write("WEIGHT(S)\n\n")

        # ── 残差方差 ──────────────────────────────
        f.write(f"RESIDUAL_VARIANCE\n{res_str}\n")

        # ── 固定效应 ──────────────────────────────
        for fx in fixed_cols:
            f.write(f"EFFECT\n{fx} cross alpha\n")

        # ── 遗传效应 + ssGBLUP 文件挂载 ──────────
        f.write(f"EFFECT\n{animal_col} cross alpha\n")
        f.write("RANDOM\nanimal\n")
        f.write(f"FILE\n{ped_file}\n")
        f.write("FILE_POS\n1 2 3 0 0\n")
        f.write(f"SNP_FILE\n{geno_file}\n")
        f.write(f"PED_DEPTH\n{opts.get('ped_depth', 0)}\n")
        f.write(f"(CO)VARIANCES\n{gen_str}\n")

        # ── 可选对角随机效应 ──────────────────────
        if diag_col:
            diag_str = get_variance_matrix(num_traits, None, "10.0")
            f.write(f"EFFECT\n{diag_col} cross alpha\n")
            f.write("RANDOM\ndiagonal\n")
            f.write(f"(CO)VARIANCES\n{diag_str}\n")

        # ── 系统参数 ─────────────────────────────
        f.write(f"\nOPTION missing {opts.get('missing_phenotype', -999)}\n")
        f.write(f"OPTION maxsnp {opts.get('max_snp', 50000000)}\n")
        f.write(f"OPTION alpha_size {opts.get('alpha_size', 25)}\n")
        f.write(f"OPTION max_string_readline {opts.get('max_string_readline', 800)}\n")
        f.write(f"OPTION max_field_readline {opts.get('max_field_readline', 100)}\n")

        # ── 阶段特有参数 ─────────────────────────
        if stage == "pregs":
            f.write("OPTION saveHinv\n")
            f.write("OPTION saveHinvOrig\n")
        elif stage == "aireml":
            f.write("OPTION method VCE\n")
            f.write("OPTION EM-REML 100\n")
            f.write("OPTION use_yams\n")
            f.write("OPTION sol se\n")
        elif stage == "blup":
            f.write("OPTION use_yams\n")
            f.write("OPTION sol se\n")

        # ── ssGBLUP H矩阵权重（blup阶段加入）────
        if stage == "blup":
            f.write(f"OPTION AlphaHinv {alpha_h}\n")
            f.write(f"OPTION BetaHinv  {beta_h}\n")
            f.write(f"OPTION TauHinv   {tau}\n")
            f.write(f"OPTION OmegaHinv {omega}\n")

    log.info(f"✅ renumf90.par 生成完毕 [{stage}] → {par_path}")
    return par_path


# ──────────────────────────────────────────────
# 从 aireml 日志解析方差组分（正则引擎）
# ──────────────────────────────────────────────
def extract_variances_from_log(log_file: Path) -> tuple[str, dict[str, str]]:
    """
    核心解析引擎：从 airemlf90 日志中提取最终收敛的方差组分。
    支持单性状标量和多性状矩阵两种格式。

    返回:
        res_str  : 残差方差字符串（可直接写入 par 文件）
        gen_dict : {效应编号str: 遗传方差字符串}
    """
    if not log_file.exists():
        raise FileNotFoundError(f"找不到日志文件: {log_file}")

    content = log_file.read_text()

    # ── 残差方差：匹配最后一次出现（收敛值）────────────────────────────────
    # airemlf90 格式示例：
    #   Residual variance(s)
    #    1.2345E+02  3.4E+01
    #    3.4E+01     8.9E+01
    res_pattern = re.compile(
        r'Residual variance\(s\)\s*\n((?:\s+[0-9]+\.[0-9]+(?:[Ee][+\-]?\d+)?(?:\s+[0-9]+\.[0-9]+(?:[Ee][+\-]?\d+)?)*\s*\n)+)',
        re.MULTILINE
    )
    res_matches = res_pattern.findall(content)
    if not res_matches:
        raise ValueError(
            "未能从日志中匹配到 'Residual variance(s)'。\n"
            "可能原因：① aireml 未收敛 ② 日志格式与预期不符（请检查 aireml.log）"
        )
    # 取最后一次出现 = 最终收敛值，清理多余空白
    res_str = "\n".join(line.strip() for line in res_matches[-1].strip().splitlines())

    # ── 遗传方差：每个随机效应单独匹配 ──────────────────────────────────────
    # 格式示例：
    #   Genetic variance(s) for effect  3
    #    5.6789E+01  1.2E+01
    #    1.2E+01     3.4E+01
    gen_pattern = re.compile(
        r'Genetic variance\(s\) for effect\s+(\d+)\s*\n'
        r'((?:\s+[0-9]+\.[0-9]+(?:[Ee][+\-]?\d+)?(?:\s+[0-9]+\.[0-9]+(?:[Ee][+\-]?\d+)?)*\s*\n)+)',
        re.MULTILINE
    )
    gen_dict: dict[str, str] = {}
    for effect_no, matrix_block in gen_pattern.findall(content):
        # 同一效应可能出现多次（迭代过程）→ 后出现的覆盖前面的，保留最终值
        gen_dict[effect_no] = "\n".join(
            line.strip() for line in matrix_block.strip().splitlines()
        )

    if not gen_dict:
        raise ValueError(
            "未能从日志中匹配到任何 'Genetic variance(s) for effect'。\n"
            "请确认 aireml 正常收敛，或检查日志中是否有错误信息。"
        )

    return res_str, gen_dict


def parse_aireml_variances(aireml_dir: Path, num_traits: int,
                            log: logging.Logger) -> tuple[str | None, str | None]:
    """
    对外接口：调用解析引擎，返回 (res_text, gen_text) 供 _patch_par_for_blup 使用。
    任何解析失败都只 warning 而不中断，让调用方决定是否降级到启动方差。
    """
    log_file = aireml_dir / "aireml.log"
    try:
        res_str, gen_dict = extract_variances_from_log(log_file)
    except (FileNotFoundError, ValueError) as e:
        log.warning(f"方差组分解析失败，将使用启动方差: {e}")
        return None, None

    log.info("✅ 成功从 aireml.log 提取收敛方差组分。")
    log.info(f"   残差方差:\n{res_str}")

    # 取效应编号最小的遗传效应作为动物遗传方差
    # （通常只有一个，多随机效应时取第一个）
    first_effect = sorted(gen_dict.keys(), key=int)[0]
    gen_str = gen_dict[first_effect]
    log.info(f"   遗传方差 (effect {first_effect}):\n{gen_str}")

    if len(gen_dict) > 1:
        log.info(f"   检测到 {len(gen_dict)} 个随机效应，已取 effect {first_effect} 作为动物遗传方差。")

    # 简单遗传力估算（单性状时打印，多性状跳过）
    if num_traits == 1:
        try:
            res_val = float(res_str.split()[0])
            gen_val = float(gen_str.split()[0])
            h2 = gen_val / (gen_val + res_val)
            log.info(f"   粗略遗传力估算 h² ≈ {h2:.4f}")
        except (ValueError, ZeroDivisionError):
            pass

    return res_str, gen_str


# ──────────────────────────────────────────────
# 格式化 GEBV 结果
# ──────────────────────────────────────────────
def format_gebv(cfg: dict, work_dir: Path, log: logging.Logger):
    """将 blupf90 的 solutions 文件整理为带列名的可读格式"""
    sol_file = work_dir / "solutions"
    if not sol_file.exists():
        log.warning("未找到 solutions 文件，跳过 GEBV 整理。")
        return

    trait_names = cfg["columns"]["traits"]
    num_traits  = len(trait_names)
    out_file    = work_dir / cfg["output"].get("gebv_file", "gebv_results.txt")

    # solutions 格式：trait effect level solution se
    # 我们只取 effect=2（动物随机效应，即 GEBV）
    gebv_dict = {}  # {animal_id: [gebv_t1, gebv_t2, ...]}

    with open(sol_file) as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) < 5:
                continue
            trait_idx = int(parts[0]) - 1
            effect    = int(parts[1])
            level     = parts[2]
            solution  = parts[3]

            # effect 编号：固定效应占前N个，动物随机效应紧随其后
            num_fixed = len(cfg["columns"]["fixed_effects"])
            animal_effect_idx = num_fixed + 1  # 1-based

            if effect == animal_effect_idx:
                if level not in gebv_dict:
                    gebv_dict[level] = ["NA"] * num_traits
                if 0 <= trait_idx < num_traits:
                    gebv_dict[level][trait_idx] = solution

    # 写出
    with open(out_file, "w") as f:
        header = "animal_id\t" + "\t".join([f"GEBV_{t}" for t in trait_names])
        f.write(header + "\n")
        for animal_id, gebvs in sorted(gebv_dict.items()):
            f.write(f"{animal_id}\t" + "\t".join(gebvs) + "\n")

    log.info(f"✅ GEBV 结果已整理 → {out_file}  (共 {len(gebv_dict)} 个个体)")


# ──────────────────────────────────────────────
# 通用命令执行（捕获 stderr，报错时打印真实原因；同时将 stdout 保存为日志文件）
# ──────────────────────────────────────────────
def _run(cmd: str, desc: str, log: logging.Logger,
         cwd: str | None = None, log_file: str | None = None):
    """
    执行 shell 命令，统一处理输出：
      - stdout 实时打到 logger（INFO 级别）
      - 若指定 log_file，同时将 stdout 写入该文件（供后续解析使用）
      - 若命令失败，将 stderr 完整打到 logger（ERROR 级别）
    """
    log.info(f"▶ {desc}")
    log.debug(f"  CMD: {cmd}")

    result = subprocess.run(
        cmd, shell=True, cwd=cwd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True
    )

    # 实时回显 stdout
    if result.stdout:
        for line in result.stdout.splitlines():
            log.info(f"  {line}")

    # 持久化 stdout 日志
    if log_file and result.stdout:
        log_path = Path(cwd or ".") / log_file
        log_path.write_text(result.stdout)
        log.debug(f"  stdout 已保存至 {log_path}")

    if result.returncode != 0:
        log.error(f"❌ 命令失败 (exit={result.returncode}): {cmd}")
        if result.stderr:
            log.error("── 软件真实报错信息 (stderr) ──────────────────")
            for line in result.stderr.strip().splitlines():
                log.error(f"  {line}")
            log.error("────────────────────────────────────────────────")
        elif result.stdout:
            log.error("（错误信息可能已包含在上方 stdout 输出中）")
        sys.exit(result.returncode)


# ──────────────────────────────────────────────
# 三阶段执行器
# ──────────────────────────────────────────────

# 每个 step 是一个 dict：
#   desc    : 描述文字（用于 echo 和日志）
#   cmd     : shell 命令字符串
#   cwd     : 工作目录（bash 脚本里会 cd 到此）
#   log_file: 可选，stdout 另存文件名（bash 脚本里追加重定向）

def run_pregs(cfg: dict, sw: dict, work_dir: Path, log: logging.Logger) -> tuple[Path, list[dict]]:
    """阶段1：renumf90 重新编号 + 计算 H 矩阵"""
    log.info("=" * 55)
    log.info("【阶段 1 / pregs】renumf90 重编号 + H 矩阵预计算")
    log.info("=" * 55)

    stage_dir = work_dir / "01_pregs"
    stage_dir.mkdir(parents=True, exist_ok=True)
    build_par(cfg, "pregs", stage_dir, log)

    renum = sw.get("renumf90", "renumf90")
    steps = [{"desc": "阶段1: renumf90 重编号 + H 矩阵预计算",
              "cmd":  f"{renum} renumf90.par",
              "cwd":  str(stage_dir),
              "log_file": None}]

    _run(steps[0]["cmd"], steps[0]["desc"], log, cwd=steps[0]["cwd"])
    log.info("✅ 阶段1 完成。重编号文件和 Hinv 矩阵已生成。")
    return stage_dir, steps


def run_aireml(cfg: dict, sw: dict, work_dir: Path, pregs_dir: Path,
               log: logging.Logger) -> tuple[Path, list[dict]]:
    """阶段2：AI-REML 方差组分估计"""
    log.info("=" * 55)
    log.info("【阶段 2 / aireml】AI-REML 方差组分估计")
    log.info("=" * 55)

    stage_dir = work_dir / "02_aireml"
    stage_dir.mkdir(parents=True, exist_ok=True)

    renum_par = pregs_dir / "renf90.par"
    if renum_par.exists():
        shutil.copy(renum_par, stage_dir / "renf90.par")
    else:
        log.warning("未找到 renf90.par，将重新生成…")
        build_par(cfg, "aireml", stage_dir, log)

    _patch_par_for_aireml(stage_dir / "renf90.par", log)

    aireml = sw.get("airemlf90", "airemlf90")
    steps = [{"desc": "阶段2: airemlf90 方差组分估计",
              "cmd":  f"{aireml} renf90.par",
              "cwd":  str(stage_dir),
              "log_file": "aireml.log"}]

    _run(steps[0]["cmd"], steps[0]["desc"], log,
         cwd=steps[0]["cwd"], log_file=steps[0]["log_file"])
    log.info("✅ 阶段2 完成。方差组分估计结束，请检查 02_aireml/aireml.log。")
    return stage_dir, steps


def _patch_par_for_aireml(par_path: Path, log: logging.Logger):
    """
    幂等追加 AIREML 所需的 OPTION 行。
    若某行已存在于文件中则跳过，避免断点续跑时重复追加。
    """
    aireml_options = [
        "OPTION method VCE",
        "OPTION EM-REML 100",
        "OPTION use_yams",
        "OPTION sol se",
    ]
    existing = par_path.read_text()
    new_lines = [opt for opt in aireml_options if opt not in existing]
    if new_lines:
        with open(par_path, "a") as f:
            for opt in new_lines:
                f.write(f"{opt}\n")
        log.debug(f"已追加 {len(new_lines)} 行 AIREML 选项到 {par_path.name}。")
    else:
        log.debug(f"{par_path.name} 中 AIREML 选项已存在，跳过追加（幂等）。")


def run_blup(cfg: dict, sw: dict, work_dir: Path,
             pregs_dir: Path, aireml_dir: Path | None,
             log: logging.Logger) -> tuple[Path, list[dict]]:
    """阶段3：blupf90 预测育种值"""
    log.info("=" * 55)
    log.info("【阶段 3 / blup】blupf90 预测 EBV/GEBV")
    log.info("=" * 55)

    stage_dir = work_dir / "03_blup"
    stage_dir.mkdir(parents=True, exist_ok=True)

    num_traits = len(cfg["columns"]["traits"])

    # 获取方差组分
    manual_cfg = cfg.get("pipeline", {}).get("manual_variance", {})
    if manual_cfg.get("use_manual"):
        res_text = manual_cfg.get("residual")
        gen_text = manual_cfg.get("genetic")
        log.info("使用 YAML 中手动指定的方差组分。")
    elif aireml_dir and (aireml_dir / "aireml.log").exists():
        res_text, gen_text = parse_aireml_variances(aireml_dir, num_traits, log)
    else:
        log.warning("未找到 aireml 结果，使用默认启动方差（精度可能受影响）。")
        res_text, gen_text = None, None

    renum_par = pregs_dir / "renf90.par"
    if renum_par.exists():
        shutil.copy(renum_par, stage_dir / "renf90.par")
        _patch_par_for_blup(stage_dir / "renf90.par", cfg, res_text, gen_text, num_traits, log)
    else:
        build_par(cfg, "blup", stage_dir, log, res_text, gen_text)

    blup = sw.get("blupf90", "blupf90")
    steps = [{"desc": "阶段3: blupf90 预测 EBV/GEBV",
              "cmd":  f"{blup} renf90.par",
              "cwd":  str(stage_dir),
              "log_file": "blup.log"}]

    _run(steps[0]["cmd"], steps[0]["desc"], log,
         cwd=steps[0]["cwd"], log_file=steps[0]["log_file"])

    if cfg.get("output", {}).get("format_gebv", True):
        format_gebv(cfg, stage_dir, log)

    log.info("✅ 阶段3 完成。EBV/GEBV 预测结束！")
    return stage_dir, steps


def _replace_variance_block(content: str, keyword: str, new_matrix: str) -> tuple[str, bool]:
    """
    在 par 文件文本中，将 keyword 行之后的数值矩阵块替换为 new_matrix。

    匹配规则：keyword 行紧跟着一行或多行"纯数字/科学计数法"行，
    直到遇到下一个非数值行（即下一个关键字）为止。

    返回 (替换后的文本, 是否成功替换)
    """
    # 数值行：以空格+数字开头（含科学计数法、负号）
    num_line = r'[ \t]*[-0-9][\d\s.Ee+\-]*'
    pattern = re.compile(
        rf'(?m)^({re.escape(keyword)})\n'   # 关键字行（保留）
        rf'({num_line}\n)+',                # 一行或多行数值（替换掉）
    )
    replacement = f'{keyword}\n{new_matrix}\n'
    new_content, n = pattern.subn(replacement, content)
    return new_content, n > 0


def _patch_par_for_blup(par_path: Path, cfg: dict, res_text: str | None,
                         gen_text: str | None, num_traits: int, log: logging.Logger):
    """
    对 renf90.par 做两件事（均幂等）：
      1. 用 AIREML 估计的方差组分替换 RESIDUAL_VARIANCE 和 (CO)VARIANCES 矩阵块
      2. 追加 BLUP 阶段所需的 OPTION 行（已存在则跳过）
    """
    opts    = cfg.get("blupf90_options", {})
    content = par_path.read_text()

    # ── 1. 替换方差矩阵 ────────────────────────────────────────────────────
    if res_text and res_text.strip():
        content, ok = _replace_variance_block(content, "RESIDUAL_VARIANCE", res_text.strip())
        if ok:
            log.info("  ✔ RESIDUAL_VARIANCE 已替换为 AIREML 收敛值。")
        else:
            log.warning("  ⚠ 未找到 RESIDUAL_VARIANCE 块，跳过替换（par 格式可能不标准）。")
    else:
        log.warning("  res_text 为空，RESIDUAL_VARIANCE 保持启动值不变。")

    if gen_text and gen_text.strip():
        # renf90.par 中可能有多个 (CO)VARIANCES 块（动物效应 + 对角随机效应）
        # 只替换第一个（动物遗传方差），对角随机效应保持原始启动值
        content, ok = _replace_variance_block(content, "(CO)VARIANCES", gen_text.strip())
        if ok:
            log.info("  ✔ (CO)VARIANCES（动物遗传方差）已替换为 AIREML 收敛值。")
        else:
            log.warning("  ⚠ 未找到 (CO)VARIANCES 块，跳过替换。")
    else:
        log.warning("  gen_text 为空，(CO)VARIANCES 保持启动值不变。")

    # ── 2. 幂等追加 BLUP 专用 OPTION ──────────────────────────────────────
    blup_options = [
        "OPTION use_yams",
        "OPTION sol se",
        f"OPTION AlphaHinv {opts.get('alpha_h', 0.95)}",
        f"OPTION BetaHinv  {opts.get('beta_h',  0.05)}",
        f"OPTION TauHinv   {opts.get('tau',  1.0)}",
        f"OPTION OmegaHinv {opts.get('omega', 1.0)}",
    ]
    new_options = [opt for opt in blup_options if opt.split()[1] not in content]
    if new_options:
        content += "\n" + "\n".join(new_options) + "\n"
        log.debug(f"  已追加 {len(new_options)} 行 BLUP 选项。")
    else:
        log.debug("  BLUP OPTION 已存在，跳过追加（幂等）。")

    # ── 3. 原子写回 ────────────────────────────────────────────────────────
    par_path.write_text(content)
    log.info(f"  ✔ {par_path.name} 已更新。")


# ──────────────────────────────────────────────
# Bash 脚本生成
# ──────────────────────────────────────────────
def write_bash_script(all_steps: list[dict], script_path: str,
                      work_dir: Path, log: logging.Logger):
    """
    将收集到的所有 step 写成一个可逐步执行的 bash 脚本。
    每个 stage 之间用分隔注释隔开，方便手动从任意阶段续跑。
    """
    lines = [
        "#!/bin/bash",
        "# ============================================================",
        "# ssGBLUP 分析流水线 — 自动生成脚本",
        f"# 生成命令: python gs_pipeline.py --run 0 ...",
        "# 用法: bash {script_path}  或逐段复制到终端执行",
        "# ============================================================",
        "set -euo pipefail   # 任意命令失败立即退出",
        "",
        f"mkdir -p {work_dir}",
        "",
    ]

    for step in all_steps:
        desc = step['desc']
        cwd  = step['cwd']
        cmd  = step['cmd']
        lf   = step.get('log_file')
        lines.append(f"# ── {desc} {'─' * max(0, 50 - len(desc))}")
        lines.append(f"echo '[INFO] 开始: {desc}'")
        lines.append(f"cd {cwd}")
        if lf:
            lines.append(f"{cmd} 2>&1 | tee {lf}")
        else:
            lines.append(cmd)
        lines.append(f"echo '[INFO] 完成: {desc}'")
        lines.append("")

    lines.append("echo '全部阶段执行完毕！'")

    script_text = "\n".join(lines) + "\n"
    Path(script_path).write_text(script_text)
    Path(script_path).chmod(0o755)
    log.info(f"✅ Bash 脚本已生成: {script_path}")
    log.info(f"   直接运行: bash {script_path}")
    log.info(f"   或逐段复制到终端按阶段执行。")


# ──────────────────────────────────────────────
# 主入口
# ──────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(
        description="ssGBLUP 全基因组选择一键流水线",
        formatter_class=argparse.RawTextHelpFormatter,
    )
    parser.add_argument("--config", required=True, help="YAML 配置文件路径")
    parser.add_argument("--stages", nargs="+",
                        choices=["pregs", "aireml", "blup"],
                        help="覆盖 YAML 中的 stages 设置（用于断点续跑）")
    parser.add_argument("--run", dest="run_mode", type=int,
                        choices=[0, 1], default=1,
                        metavar="{0,1}",
                        help="1 = 直接执行（默认）\n0 = 仅生成 bash 脚本，不运行任何软件")
    parser.add_argument("-b", "--bash_script", default="run_gs_pipeline.sh",
                        help="--run 0 时生成的脚本文件名（默认: run_gs_pipeline.sh）")
    args = parser.parse_args()

    # 加载配置
    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    log = setup_logger(cfg["project"].get("log_level", "INFO"))
    log.info(f"项目: {cfg['project']['name']}")
    log.info(f"运行模式: {'直接执行' if args.run_mode == 1 else '生成 bash 脚本 → ' + args.bash_script}")

    # 工作目录
    work_dir = Path(cfg["project"]["work_dir"])
    work_dir.mkdir(parents=True, exist_ok=True)

    # 软件路径
    sw = load_software(cfg)

    # 阶段列表（命令行优先，否则读 YAML）
    stages = args.stages or cfg.get("pipeline", {}).get("stages", ["pregs", "aireml", "blup"])
    log.info(f"将执行阶段: {stages}")

    # 可选：自动转换 VCF
    maybe_convert_vcf(cfg, sw, work_dir, log)

    # ── --run 0：仅收集命令，写脚本后退出 ──────────────────────────────────
    if args.run_mode == 0:
        log.info("--run 0 模式：预生成所有 par 文件和目录结构，收集命令写入脚本…")
        all_steps: list[dict] = []

        # 预建目录 + 生成 par 文件（不执行任何生信软件）
        if "pregs" in stages:
            stage_dir = work_dir / "01_pregs"
            stage_dir.mkdir(parents=True, exist_ok=True)
            build_par(cfg, "pregs", stage_dir, log)
            renum = sw.get("renumf90", "renumf90")
            all_steps.append({"desc": "阶段1: renumf90 重编号 + H 矩阵预计算",
                               "cmd":  f"{renum} renumf90.par",
                               "cwd":  str(stage_dir),
                               "log_file": None})

        if "aireml" in stages:
            stage_dir = work_dir / "02_aireml"
            stage_dir.mkdir(parents=True, exist_ok=True)
            # 尝试从 pregs 目录复制 par，否则重新生成
            pregs_par = work_dir / "01_pregs" / "renf90.par"
            if pregs_par.exists():
                shutil.copy(pregs_par, stage_dir / "renf90.par")
            else:
                build_par(cfg, "aireml", stage_dir, log)
            _patch_par_for_aireml(stage_dir / "renf90.par", log)
            aireml = sw.get("airemlf90", "airemlf90")
            all_steps.append({"desc": "阶段2: airemlf90 方差组分估计",
                               "cmd":  f"{aireml} renf90.par",
                               "cwd":  str(stage_dir),
                               "log_file": "aireml.log"})

        if "blup" in stages:
            stage_dir = work_dir / "03_blup"
            stage_dir.mkdir(parents=True, exist_ok=True)
            pregs_par = work_dir / "01_pregs" / "renf90.par"
            if pregs_par.exists():
                shutil.copy(pregs_par, stage_dir / "renf90.par")
                # run 0 模式下方差未知，_patch 只追加 OPTION 不替换矩阵
                _patch_par_for_blup(stage_dir / "renf90.par", cfg,
                                    None, None,
                                    len(cfg["columns"]["traits"]), log)
            else:
                build_par(cfg, "blup", stage_dir, log)
            blup = sw.get("blupf90", "blupf90")
            all_steps.append({"desc": "阶段3: blupf90 预测 EBV/GEBV",
                               "cmd":  f"{blup} renf90.par",
                               "cwd":  str(stage_dir),
                               "log_file": "blup.log"})

        write_bash_script(all_steps, args.bash_script, work_dir, log)
        log.info("提示: aireml 跑完后请手动将收敛方差填入 03_blup/renf90.par，")
        log.info("      或使用 --run 1 --stages blup 让 pipeline 自动注入。")
        return

    # ── --run 1：直接执行三阶段 ─────────────────────────────────────────────
    pregs_dir  = None
    aireml_dir = None

    if "pregs" in stages:
        pregs_dir, _ = run_pregs(cfg, sw, work_dir, log)
    else:
        pregs_dir = work_dir / "01_pregs"
        if not pregs_dir.exists():
            log.error("跳过 pregs 但找不到 01_pregs 目录，请先运行 pregs 阶段。")
            sys.exit(1)

    if "aireml" in stages:
        aireml_dir, _ = run_aireml(cfg, sw, work_dir, pregs_dir, log)
    else:
        aireml_dir = work_dir / "02_aireml"

    if "blup" in stages:
        run_blup(cfg, sw, work_dir, pregs_dir, aireml_dir, log)

    log.info("全部分析流程完成！")


if __name__ == "__main__":
    main()
