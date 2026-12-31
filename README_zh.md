# ABACUS Martyna–Tuckerman 静电修正基准与复现数据集

[English README](README.md) · [完整清单 (MANIFEST)](MANIFEST.md) · [上游 PR `deepmodeling/abacus-develop#8688`](https://github.com/deepmodeling/abacus-develop/pull/8688)

本仓库归档了 ABACUS 自洽 Martyna–Tuckerman（`assume_isolated mt_0d` / `mt_2d`）分子与板层静电修正（[PR #8688](https://github.com/deepmodeling/abacus-develop/pull/8688)）所需的全部可复现输入文件、生成与分析脚本、汇总 CSV 数据集以及脱敏运行日志。所有算例均在 [Open-SAI 集群](https://www.open-sai.com/?lang=en-US) 上完成实测。

## 仓库内容总览

| 目录 | 包含内容 | 说明 |
| --- | --- | --- |
| `inputs/` | 599 份可复现输入文件（ABACUS 的 `INPUT`/`STRU`/`KPT` 与 CP2K 的 `mt.inp`） | 覆盖 PW 与 LCAO 下的中性/带电 H₂O 与 H₃O⁺、立方/长方分子胞、正交与六方板层、HSE06 杂化泛函、对称轴合法性检验以及 CP2K 2026.2 对照 |
| `outputs/` | 279 份脱敏核心输出日志（`running_scf.log` / `warning.log` / `eig_occ.txt` / `cp2k.out`） | 保留复核所需的完整收敛与物理量摘要，剔除集群主机信息及大体积网格/波函数二进制转储 |
| `data/` | 32 份聚合 CSV 数据表 | 涵盖 401 个初始扫描点、66 组五点有限差分力与面内应力检验、带电板层 15–25 Å 真空收敛、跨边界平移不变性、HSE06 多卡/多核一致以及对称性与力标签核对 |
| `scripts/` | 10 个输入生成、数据分析与离线校验脚本 | `scripts/verify.py` 可完全离线核对归档输入输出配对与 66 组有限差分导数 |
| `pseudopotentials/` | 2 份 Schlipf–Gygi ONCV PBE 赝势（`H`, `O`） | 原样保留上游文件及原始 CC BY-SA 4.0 版权声明 |

## 核心验证结果摘要

- **五点有限差分力与应力检验（带电六方板层复跑，PW 与 LCAO）**：原子受力最大绝对误差 `<= 7.01e-5 eV/Å`，面内应力（含剪切分量）最大绝对误差 `<= 6.94e-4 kbar`。
- **带电板层真空层厚度收敛（15 → 25 Å，`mt_2d`）**：直接总能变化为 `+2.01e-8 eV`（LCAO 60 Ry）与 `-1.12 meV`（PW 70 Ry）；PW 70 Ry 下各面内片层应力分量 $`L\sigma`$ 变化均 `< 0.00573 N/m`。
- **杂化泛函多进程一致性（中性 LCAO HSE06，LibRI + CUDA Libxc）**：在 `mt_0d` 与 `mt_2d` 两种模式下，1 卡 GPU、2 卡 GPU 与 2 核 CPU 的总能一致性均在 `2e-11 eV` 以内。
- **跨软件尺寸趋势对照**：提供 14 组 CP2K 2026.2 Martyna–Tuckerman 对照输入与输出（`inputs/cp2k_reference/`、`outputs/cp2k_reference/`、`data/reference.csv`），可用于在各软件内部独立对比随盒子尺寸变化的趋势。

## 快速上手

### 1. 离线核验归档数据

仅需 Python 3.9+ 与 NumPy：

```bash
python3 scripts/verify.py
```

该脚本会离线校验归档的输入输出文件配对（195 份 ABACUS 日志 + 14 份 CP2K 日志），并直接基于归档 CSV 重算全部 66 组五点有限差分力与应力误差。

### 2. 重新生成输入或复跑算例

查看可用算例批次并在 `runs/` 下生成新输入：

```bash
python3 scripts/cases.py --help
python3 scripts/cases.py scan
```

若使用本机或集群上的 ABACUS 可执行文件复跑，可传入 `--exe /path/to/abacus`；LCAO 算例需提供 ABACUS 仓库 `tests/PP_ORB` 中的 `O_gga_6au_60Ry_2s2p1d.orb` 与 `H_gga_6au_60Ry_2s1p.orb`（放进 `orbitals/` 目录或通过 `--orbitals DIR` 指定）。

重新生成或复跑 CP2K 2026.2 对照算例（需配置 `BASIS_MOLOPT` 与 `GTH_POTENTIALS`）：

```bash
python3 scripts/reference.py
# 或指定 CP2K 可执行文件直接运行：
python3 scripts/reference.py --exe cp2k.psmp
```

各批次与 CSV 的对应关系、字段单位定义、版本对应说明以及后处理脚本执行顺序（`analyse.py` → `background.py` → `summary.py`）详见 [MANIFEST.md](MANIFEST.md)。

## 许可与署名

- 本仓库原创基准脚本、输入模板、汇总 CSV 与文档采用 [Apache License 2.0](LICENSE) 许可。
- `pseudopotentials/` 中原样保留的两份 ONCV PBE 赝势沿用其原始 [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/) 许可（Copyright 2015 The Regents of the University of California；[Schlipf & Gygi 2015](https://doi.org/10.1016/j.cpc.2015.05.011)、[Hamann 2013](https://doi.org/10.1103/PhysRevB.88.085117)）。
