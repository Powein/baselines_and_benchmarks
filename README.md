# sphandipc_bench

`sphandipc_bench` 是与 [`sphandipc`](../sphandipc/README.md) 并列的独立基准测试、资产管理、实验矩阵与跨求解器对比框架。

Phase 1 已实现 CPU/CUDA 原生接入、Stanford 资产预处理、SI 算例包、受控消融和双轨可视化。外部基线可通过 Python entry point 注册适配器，共享同一套轨迹、指标和几何导出。

## 运行第一个实验

在本目录使用 Python 3.12，从具有虚拟环境的终端执行以下命令。CPU 实验使用并列主仓的 `build/sphipc_benchmark_cpu`，Windows 自动选择 `.exe`。

```sh
python -m pip install -e ".[assets,test]"
python -m sphbench solvers check sphipc_cpu
python -m sphbench run smoke_drop --solver sphipc_cpu --export-review --with-tets
python -m pytest -q
```

每次运行都会打印独立结果目录。`preview/keyframes_sheet.png` 展示液滴与软垫的侧视、俯视和斜视图。`review_seq/sequence_manifest.json` 给出每帧的物理时间及 PLY、OBJ、VTU 文件。

```sh
bench suite run smoke --solvers sphipc_cpu sphipc_cuda --export-review --with-tets
bench assets prepare stanford_bunny --variant standard
bench assets verify stanford_bunny --variant standard
```

`smoke` 只改变 `physics.surface_tension`。输出的 `compare/` 包含同一物理时钟的并排图板、视频、曲线和汇总表。单端路径配置、资产与 IR 字段、新算例和适配器接入见[运行与扩展手册](docs/05_phase1_workflow.md)。

## 与并列目录的职责边界

| 目录 | 职责 | 不负责 |
|---|---|---|
| [`SPHandIPC_INTENT/`](../SPHandIPC_INTENT/README.md) | 研究意图、论文卖点、物理红线 | 不放具体基准代码与数据 |
| [`SPHandIPC_选项B_开发规格/`](../SPHandIPC_选项B_开发规格/README.md) | 主求解器数值/GPU 规格与阶段验收归档 | 不管理新扩展的多求解器基准套件 |
| [`sphandipc/`](../sphandipc/README.md) | 核心 C++/CUDA 物理求解器、原生数组入口与 38 项 CTest | 不耦合第三方资产预处理、多基线调度和跨求解器汇总 |
| **`sphandipc_bench/`（本仓）** | 3D 资产清单与网格预处理、算例库、消融/对比矩阵、Solver Adapter、统一结果存档、通用/专用指标、快速示意图与 Review 序列导出 | 不修改主求解器核心物理方程（求解器原生能力扩展在 `sphandipc/` 完成） |

## 规划目录骨架

```text
sphandipc_bench/
├── README.md
├── .gitignore
├── pyproject.toml
├── docs/                                # 设计规格与分阶段 Code Agent Prompts（已落盘）
│   ├── 01_architecture_and_requirements.md
│   ├── 02_emitter_outflow_solver_spec.md
│   ├── 03_benchmark_catalog_and_baselines.md
│   └── 04_code_agent_prompts.md
├── assets/
│   ├── manifest.json                    # Git 跟踪：资产来源、SHA-256、归一化与四面体化参数
│   ├── raw/                             # .gitignore：下载或放入的原始 OBJ/PLY/STL
│   └── processed/                       # .gitignore：确定性生成的归一化表面网、P1/P2 四面体与缓存
├── cases/                               # 声明式算例定义与几何/流体构造器（按组组织）
│   ├── g1_adhesion_cohesion/            # 静滴、毛细管、方变圆、双液滴合并、涂层对换
│   ├── g2_mesoscale_fluid/              # 冲刷圆球、液冠、双管合并、水钟
│   ├── g3_ipc_wet_coupling/             # 水射 Armadillo、Armadillo 浸液提起、湿球高速碰撞
│   └── g4_flagship_self_contact/        # 表面张力折纸、Bunny 兔耳吸合、湿软球团聚、青蛙 v2
├── suites/                              # 实验矩阵（消融对照、分辨率收敛、跨求解器对比）
├── src/sphbench/                        # 框架核心 Python 包
│   ├── cli.py                           # 统一入口：assets / build-case / run / audit / measure / preview / export-review / compare
│   ├── assets/                          # 拉取、哈希校验、缩放对齐、四面体化、P2 升阶、SDF 流体采样
│   ├── ir.py                            # Benchmark IR v2 打包、校验、单变量对照指纹检查
│   ├── adapters/                        # SolverAdapter 基类、sphipc_next 适配器、外部基线适配器
│   ├── trajectory.py / metrics.py       # 标准逐帧读写、指标和审计
│   └── visuals.py / review.py           # PNG、MP4、曲线及 PLY/OBJ/VTU
├── tests/                               # 框架单测与端到端冒烟测试
└── runs/                                # .gitignore：所有运行结果、完整轨迹、指标、示意图与 Review 序列
```

## 设计文档导航

开工前按顺序阅读以下 4 份文档：
1. [01_architecture_and_requirements.md](docs/01_architecture_and_requirements.md)：系统需求分析、6 层架构、资产管线、Benchmark IR v2、统一产出与可视化协议。
2. [02_emitter_outflow_solver_spec.md](docs/02_emitter_outflow_solver_spec.md)：`sphandipc` C++/CUDA 求解器原生动态粒子发射器（Emitter）与流出域（Outflow）扩展规格。
3. [03_benchmark_catalog_and_baselines.md](docs/03_benchmark_catalog_and_baselines.md)：全部 16 个算例的物理/几何/消融/指标详表，以及图形学权威基线与 `SolverAdapter` 契约。
4. [04_code_agent_prompts.md](docs/04_code_agent_prompts.md)：可直接复制发给 Code Agent 的分阶段实施 Prompts（Phase 0 至 Phase 4）。
