# sphandipc_bench

`sphandipc_bench` 是面向 **SPH–FEM–IPC 湿接触与大变形流固耦合求解器** 的基准评测与对比平台，提供：

- **SI 制受控算例库**（Group 1–4 及外部基线对照，共 26 个已登记算例、34 个受控套件，软体统一使用 P1 四面体）；
- **求解器无关的 Benchmark IR v2** 与自动单变量受控核验（SHA-256 资产指纹 + 原生 `--contact-health` 初态体检）；
- **统一求解器适配契约（`SolverAdapter`）** 内置 `sphipc_cpu` / `sphipc_cuda`，通过 Python entry points 选装 SPlisHSPlasH、CPS、PeriDyno、Sticky IPC、Probst 和 Qiao 插件。
- **逐段独立几何审计、物理测量探针、快速多视角预览与渲染导出**：一键生成 `fluid_*.ply` + 按材质分组的 `solid_*.obj` + `solid_tet_*.vtu` 序列，便于导入 Blender / Houdini / ParaView。

---

准备新增算例或复跑时，先查[已有实验与复用入口](docs/guides/benchmarks.md#新增实验前先查什么)。可以按现象找对照、按运行编号查轨迹，或在新机器上先核对输入。

## 快速开始

### 1. 安装与环境配置

推荐使用 Python 3.12 虚拟环境，在仓库根目录执行：

```sh
# 完整安装（含 3D 网格修复/四面体化资产工具与测试套件）
python -m pip install -e ".[assets,test]"

# 若只需运行与后处理（不重新构建四面体资产）
python -m pip install -e .
```

如本机并列放置了 `sphandipc` 主求解器仓库（`../sphandipc/build/`），默认会自动发现可执行文件；若求解器或数据盘位于其他位置，可在仓库根目录创建 `local_paths.json`（已被 `.gitignore` 忽略）或设置环境变量 `SPHBENCH_*`，详见 [运行与扩展手册](docs/guides/workflow.md#安装与路径配置)。

### 2. 验证安装与烟雾测试

```sh
# 检查可用求解器适配器及版本指纹
bench solvers check sphipc_cpu
bench solvers check sphipc_cuda

# 列出所有已登记算例
bench case list

# 运行最小烟雾算例并导出渲染 Review 序列
bench run smoke_drop --solver sphipc_cpu --export-review --with-tets

# 核验受控对比套件（检查单变量差异与初态净空）
bench suite verify g1_cube_to_sphere --resolution base

# 运行全量单元测试
python -m pytest -q
```

> 说明：`bench` 与 `python -m sphbench` 等价。每次运行都会写入独立的 `runs/` 子目录；原始轨迹、二进制输入缓存和大型视频默认由 `.gitignore` 保留在本地，轻量化图板、曲线与汇总表格随 Git 版本化。

---

## 已登记算例总览

以下为当前可通过 `bench run` / `bench suite run` 直接运行的全部算例（规划中的后续算例与外部基线接入说明见 [算例总目录与基线契约](docs/guides/benchmarks.md)）：

| 分组 | 算例 ID | 核心物理展示 | 正式报告 |
|---|---|---|---|
| **Smoke** | `smoke_drop` | 最小液滴碰撞与管线冒烟 | — |
| **Group 1 · 基础机理** | `g1_sessile_drop`、`g1_capillary_tube`、`g1_cube_to_sphere`、`g1_droplet_coalescence`、`g1_coating_swap` | 接触角铺展、毛细升降、方块变球、双滴合并、软/刚板涂层互换断桥留液 | [Group 1 实跑报告](docs/reports/group1_adhesion_cohesion.md) |
| **Group 1 · 自由面振荡** | `g1_oscillating_drop` | 零重力椭球液滴的轴向振荡、周期及衰减 | [自由面与软基底](docs/reports/low_complexity_drops.md) |
| **Group 2 · 中尺度流体** | `g2_droplet_crown_splash`、`g2_stream_over_sphere`、`g2_colliding_jets`、`g2_water_bell` | 液冠飞溅、绕球润湿射流、双斜射流液叶、水钟（含连续发射/流出） | [Group 2 实跑报告](docs/reports/group2_mesoscale_fluid.md) |
| **Group 3 · 湿软体 IPC** | `g3_armadillo_water_jet`、`g3_armadillo_dip_lift`、`g3_wet_soft_balls_collision` | 斜射流冲软 Armadillo、背夹倒置浸提挂滴、包膜软球对撞粘连与 0/0/0 审计 | [Group 3 实跑报告](docs/reports/group3_soft_wet_ipc.md) |
| **Group 3 · 简单几何** | `g3_elastocapillary_clumping`、`g3_dam_baffle`、`g3_wet_pickup` | 倒挂双片、两种尺度下的挡板冲击、自由软块拉脱 | [双片、溃坝与拾取](docs/reports/low_complexity_soft.md) |
| **Group 3 · 自由面耦合** | `g3_heavy_floater`、`g3_drop_impact` | 重球浮沉和刚柔基底对液滴回弹的影响 | [自由面与软基底](docs/reports/low_complexity_drops.md) |
| **Group 4 · 高难度主图** | `g4_sponge_squeeze`、`g4_sponge_squeeze_v2` | 开孔多孔海绵吸水、大变形挤压排液（网下挂珠成雨）、抬板回弹与柔软亲水红鸭自由浮起 | [V1 单鸭基线](docs/reports/group4_sponge_squeeze_v1.md) · [V2 玻璃腔双鸭展示版](docs/reports/group4_sponge_squeeze_v2.md) |
| **外部基线对齐（Jeske23）** | `jeske_sessile_calibration`、`jeske_covered_sphere`、`jeske_fluid_chain`、`jeske_water_bell`、`jeske_water_bell_deep` | 与 SPlisHSPlasH（`jeske23` / `akinci13`）的同几何同钟对齐与长窗对照 | [基线搭建](docs/reports/baseline_jeske23_setup.md) · [双向对齐](docs/reports/baseline_jeske23_alignment.md) · [长窗研究](docs/reports/baseline_jeske23_long_window.md) |

---

**本轮 6 个新算例与 7 个复测算例**的正式结果见[实跑汇总](docs/reports/dec12.md)与[画面及几何复核](docs/reports/dec12_visual.md)。原始短窗报告保留历史输入与结果。新时钟、受控工况与实际观察边界见 [Group 1–3 延窗复测](docs/reports/extended_groups.md) 和 [Jeske23 同窗对照](docs/reports/extended_jeske.md)。溃坝的微尺度版本使用 `g3_dam_baffle_wet` 套件。两组对撞射流的延窗套件为 `jeske_chain_extended` 和 `jeske_bell_extended`。

## 仓库目录结构

```text
sphandipc_bench/
├── src/sphbench/          # 核心框架：IR 构包、控制校验、原生适配器、探针、审计、可视化与 Review 导出
├── cases/                 # 按 Group 1–4 与外部对照分组的 SI 算例构造器（及 Group 4 预置 P1 网格）
├── suites/                # 单变量受控消融与跨求解器对比套件定义（JSON）
├── assets/                # 外部 3D 扫描资产清单（manifest.json，原始/处理缓存由 .gitignore 忽略）
├── plugins/               # 可选外部求解器插件（如 SPlisHSPlasH 适配器）
├── scripts/               # 按用途分类的诊断、专题分析与 Mitsuba 渲染脚本（见 scripts/README.md）
├── tests/                 # 框架、几何、探针与插件自动化测试
└── docs/
    ├── guides/            # 核心手册、架构规范、算例目录与基线接入契约（新成员优先看这里）
    ├── reports/           # Group 1–4 正式实跑报告、Jeske23 基线对比与 CUDA 性能实测报告
    └── archive/           # 历史阶段门控、早期基线与本机运行台账（仅供科研追溯）
```

---

## 文档导航

### 核心指南（推荐接手顺序）
- [运行与扩展手册](docs/guides/workflow.md) — 安装路径、命令行用法、新增算例/探针、导出 Blender/ParaView Review 序列、接入外部求解器
- [算例总目录与基线契约](docs/guides/benchmarks.md) — Group 1–4 算例清单（区分已实现与规划中）、受控变量规范与 `SolverAdapter` 接口
- [基础与低复杂度对比算例及窗口延展设计规格](docs/guides/low_complexity_benchmark_design.md) — 6 个低复杂度同行对比新算例与 7 个现有短窗算例的延展目标、现象判据与交付口径
- [外部基线复现与受控消融实施方案](docs/guides/baseline_and_ablation_plan.md) — 已接入插件的适用范围、可选扩展、内部消融开关、分辨率加密与验收清单
- [系统架构与 Benchmark IR v2](docs/guides/architecture.md) — 六层架构、资产预处理门禁、IR v2 二进制数组与运行目录规范
- [原生粒子发射与流出接口](docs/guides/emitter_outflow_spec.md) — 固定槽位动态粒子池、`emitters.txt` / `outflows.txt` 协议与审计规则
- [脚本目录索引](scripts/README.md) — 通用诊断与专题后处理/渲染脚本分类说明

### 正式报告与性能实测
- [实验协议与历史结果](docs/guides/benchmarks.md#实验协议与历史结果)列出沿用同一 ID 的工况变化。[交付核验](docs/reports/dec12.md#如何复查)区分仓内副本校验与从本地轨迹重算总表。报告中的 MP4 和 Review 序列仅在保存了对应运行文件的机器上可用。
- 可选基线的实跑范围和限制见 [CPS 两相分裂](docs/reports/baseline_cps_xie23.md)、[PeriDyno 自由面](docs/reports/baseline_peridyno_liu26.md) 与 [Sticky IPC 法向黏附](docs/reports/baseline_sticky_ipc.md)。
- 新增[规定接触角的三维静滴](docs/reports/baseline_qiao26.md)、[隐式压力与表面张力](docs/reports/baseline_probst24.md)、[球间毛细力和实验参照](docs/reports/baseline_bridge_reference.md)、[作者湿布场景](docs/reports/baseline_wetcloth_fei18.md)。[对比选型与证据范围](docs/reports/baseline_evidence.md)说明各组能回答的问题。
- 实验报告：[Group 1](docs/reports/group1_adhesion_cohesion.md) · [Group 2](docs/reports/group2_mesoscale_fluid.md) · [Group 3](docs/reports/group3_soft_wet_ipc.md) · [Group 4 海绵 V1](docs/reports/group4_sponge_squeeze_v1.md) · [Group 4 海绵 V2](docs/reports/group4_sponge_squeeze_v2.md)
- 外部基线：[Jeske23 搭建与验证](docs/reports/baseline_jeske23_setup.md) · [双向物性对齐](docs/reports/baseline_jeske23_alignment.md) · [长窗对照研究](docs/reports/baseline_jeske23_long_window.md)
- CUDA 性能：[2026-12-09 P1 海绵与双软球的配对短窗](docs/reports/perf_cuda_p1_20261209/README.md) · [2026-12-05 湿接触软体加速](docs/reports/perf_cuda_20261205/README.md) · [2026-12-04 整理回归](docs/reports/perf_cuda_20261204/cleanup_regression.md)（[第一轮](docs/reports/perf_cuda_20261204/round1/README.md) · [第二轮](docs/reports/perf_cuda_20261204/round2/README.md)）
- 历史归档：[早期物理门控与本机台账](docs/archive/README.md)
