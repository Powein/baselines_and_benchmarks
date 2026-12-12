# 外部基线复现与受控消融实施方案

> **文档定位**：本文档是 `sphandipc_bench` 开展**外部基线复现、内部物理消融与分辨率加密对照**的工程执行说明。后续新增插件、配置对比套件、跑正式实验和写报告时，参考本文档的接口、路径和验收标准落地。
> 相关文档：[算例总目录与基线能力对比](benchmarks.md) · [运行与扩展手册](workflow.md) · [系统架构与 Benchmark IR v2](architecture.md)

本文档聚焦四件具体的工程事：
1. **外部基线怎么接** 六组插件覆盖 SPlisHSPlasH、IPC Toolkit 法向黏附、PeriDyno 自由面、CPS、Probst 单相自由面与 Qiao 固定板润湿。完整 PolyFEM 仍为备选路线。
2. **对比算例怎么选**：给每个外部基线先留好场景空位，说明大概配几个例子、从什么物理角度设计算例才能自然凸显优势而不显得刻意；
3. **内部开关消融与分辨率加密怎么做**：梳理自己求解器内部开关对照（干态、关张力、去润湿差、刚体、黏度等）以及粗/中/细加密对比的常规配法；
4. **怎么算做到位**：给出逐项可勾选的软件工程核对清单，帮助确保每组结果都能稳定复现、如实披露并放心进论文。

---

## 1. 外部基线复现清单与插件工程规格

### 1.1 统一的插件架构约定

外部求解器优先做成与 `plugins/splishsplash/` 相同的可选插件，尽量少改 `src/sphbench/` 核心流程、不污染主 `.venv` 依赖：

```text
sphandipc_bench/
└── plugins/
    ├── splishsplash/          # 已完成：jeske23, akinci13
    ├── sticky_ipc/            # sticky_ipc，Fang 等法向黏附子集
    ├── peridyno/              # peridyno_liu26，Liu 等自由面 GPU 核
    ├── qiao/                  # qiao26，规定接触角的固定板润湿
    ├── probst/                # probst24_free，单相压力与表面张力
    └── cps/                   # cps_xie23，Xie 等两相分裂及同方程控制
```

每个插件建议按以下 6 条基本工程习惯来实现：
1. **独立注册**：在 `plugins/<name>/pyproject.toml` 的 `[project.entry-points."sphbench.adapters"]` 注册 `solver_id`，继承 `sphbench.adapters.SolverAdapter` 并实现全部抽象方法（见 [SolverAdapter 契约](benchmarks.md#32-solveradapter-接口契约)）。
2. **环境与路径隔离**：外部可执行文件或独立 Python/conda 环境路径，优先通过环境变量 `SPHBENCH_*` 或仓库根目录被 `.gitignore` 忽略的 `local_paths.json` 传入（环境变量优先），不在代码里写死本机绝对路径。
3. **版本指纹留痕**：`check_available()` 实际探测外部程序可用性，并返回版本号、后端硬件、可执行文件/worker 脚本的 SHA-256（若对接本地源码仓库，顺带记录 `git rev-parse HEAD` 和工作区状态）；缺失依赖时抛出清晰的配置指引。
4. **参数透明映射**：`prepare_input()` 校验 Benchmark IR v2，遇到自身不支持的物理项直接 `raise ValueError` 明确提示（避免静默丢弃），并把“SI 原生参数 → 外部求解器参数”的对照写入 `native_raw/parameter_mapping.json`。
5. **成本与原件留存**：`run()` 保留原生配置文件、标准输出/错误日志与原始帧于 `native_raw/`，并写出 `cost.json`（含 `exit_code`、`wall_time_s`、`outer_frames`、`ms_per_outer_frame`、`peak_ram_mib`、`peak_vram_mib`）。
6. **诚实能力声明**：`capabilities()` 按真实物理能力填布尔值；对方不具备流体、密度、连续 CCD 或四面体翻转审计时填 `False`，下游汇总表显示 `N/A`，不以 `0` 冒充。

---

### 1.2 外部基线接入规格

#### 基线 1：`SPlisHSPlasH` — Jeske et al. (2023/2024) & Akinci et al. (2013)

- **对应文献**：
  - Jeske et al., *Implicit Surface Tension for SPH Fluid Simulation*, ACM TOG 43(1), 2023 online / SIGGRAPH 2024 (`10.1145/3631936`)
  - Akinci et al., *Versatile Surface Tension and Adhesion for SPH Fluids*, ACM TOG 32(6), SIGGRAPH Asia 2013 (`10.1145/2508363.2508395`)
- **当前状态**：**已完成并实跑验收**（[搭建报告](../reports/baseline_jeske23_setup.md) · [双向对齐](../reports/baseline_jeske23_alignment.md) · [长窗对照](../reports/baseline_jeske23_long_window.md)）。
- **工程位置与配置**：`plugins/splishsplash/`，注册 `jeske23` 与 `akinci13`，路径键 `SPHBENCH_SPLISHSPLASH_PYTHON` / `splishsplash_python`（指向含 `pysplishsplash==3.0.0` 的独立 venv）。
- **后续维护范围**：保持现有测试通过（卸载插件时核心测试不报错）；若后续新增刚壁或自由面算例需要对照，直接复用现有插件和 `external_baselines.splishsplash` 字段即可，不另起新轮子。

---

#### 基线 2 · Fang et al. (IEEE TVCG 2024, Sticky IPC)

- **对应文献**：Yu Fang, Minchen Li, Yadi Cao, Xuan Li, Joshuah Wolper, Yin Yang, Chenfanfu Jiang. *Augmented Incremental Potential Contact for Sticky Interactions*. IEEE TVCG, Vol. 30, No. 8, pp. 5596–5608, 2024（DOI `10.1109/TVCG.2023.3295656`）。
- **上游代码**：`https://github.com/polyfem/polyfem`（集成 `https://github.com/ipc-sim/ipc-toolkit` 的法向/切向黏附势）。
- [法向黏附实跑报告](../reports/baseline_sticky_ipc.md) 使用 [IPC Toolkit 插件](../../plugins/sticky_ipc/)，`SPHBENCH_STICKY_PYTHON` 指向独立环境。显式输入 `external_baselines.ipctk.sticky_ipc` 的 `eps_c`、`dhat_p`、`dhat_a`，可另设 `adhesion_set`、`between_bodies`、`newton_tol`。已用于干态 P1 球和夹持双片。下文保留完整 PolyFEM 集成的原始规划，当前插件未覆盖切向黏附或 PolyFEM 驱动。

##### 后续可选的 PolyFEM 路线

- **插件设计与部署**：
  - 目录与入口：`plugins/polyfem/`，注册 `solver_id = "sticky_ipc"`。
  - **首选运行方式（独立二进制）**：调用预编译或本地编译的 `PolyFEM_bin`（Windows 为 `PolyFEM_bin.exe`，可从 PolyFEM GitHub Actions 下载对应平台产物或本地 CMake 编译），通过 `SPHBENCH_POLYFEM_BIN` 或 `local_paths.json` 中的 `polyfem_bin` 配置。优势是不污染 Python 环境，Windows/Linux 通用。
  - **备选运行方式**：独立 conda 环境中的 `polyfempy`（`conda install -c conda-forge polyfempy`），通过 `SPHBENCH_POLYFEM_PYTHON` / `polyfem_python` 配置，经独立 worker 子进程运行。
- **输入转换规范（IR v2 → PolyFEM JSON）**：
  - **几何与节点映射**：仅转换固体四面体网格与边界。当对照套件的基线臂包含流体槽位时，适配器自动剥离液体槽位前缀、保留全部固体四面体与节点编号顺序，保证与主求解器干态臂共享一致的 `solids_sha256`（不重新剖分或更改质量分布）。
  - **弹性本构与边界**：将 IR v2 的 `young_Pa`、`poisson`、`density_kg_m3` 映射为对应 Neo-Hookean 材料；原样迁移初始速度、重力、固定节点（`fixed`）与受驱支承轨迹（`prescribed_supports`）。
  - **黏附参数配置与多档扫描**：由于 Sticky IPC 没有物理表面张力 γ 与平衡接触角 θ，由算例或套件在 `external_baselines.polyfem.sticky_ipc` 显式提供参数块，映射到 PolyFEM JSON：
    ```json
    {
      "contact": {
        "enabled": true,
        "adhesion": {
          "adhesion_enabled": true,
          "adhesion_strength": 0.001,
          "dhat_a": 0.01,
          "dhat_p": 0.001,
          "epsa": 0.001
        }
      }
    }
    ```
  - 正式对比保留零黏附臂，并给出多档黏附强度和作用范围、对应的吸引压力及步长敏感性。在相同固体网格和物理窗口上比较回弹、压缩和分离时刻。干态不定义液桥与残液质量，记录为 `N/A`。中止窗口单列。
- **输出转换与能力声明**：
  - 从 PolyFEM 输出的逐帧 VTU/MESH/节点位移序列提取全部固体节点位置（及可选速度），按 `write_trajectory` 写入 `standard_trajectory/`（`counts.liquid_slots = 0`）。
  - `capabilities()`：`fluid=False, rigid_fixed=True, elastic=True, p2p0=False, wetting=False, prescribed_contact_angle=False, prescribed_supports=True, applied_loads=True, emitter_outflow=False, native_audit=False, continuous_ccd=False, density=False, velocities=True, peak_vram=False`（若 PolyFEM 导出自身 IPC 审计日志，可在 `native_raw/` 留档，框架侧默认运行线性四面体端点 `det F` 检查）。
- **已知注意事项**：
  - 注意检查 PolyFEM 导出网格的顶点顺序是否与输入 `.msh`/`.mesh` 一一对应（必要时保存索引映射表并在单测中用 2 个四面体刚体平移/碰撞验证节点序无错位）。
  - 注意确认 PolyFEM 在大变形撞击下的步长 `dt` 与外层帧率对齐，导出帧落在共同观察时钟上。

---

#### 基线 3：`PeriDyno` — Liu et al. (SIGGRAPH 2026)

- **对应文献**：Shusen Liu, Yuzhong Guo, Lixin Ren, Ying Qiao, Xiaowei He. *A Nonlocal Unified Variational Framework for Free Surface Flows*. ACM SIGGRAPH 2026（DOI `10.1145/3799902.3811196`）。
- **上游代码**：`https://github.com/peridyno/peridyno`（C++/CUDA）。
- [两档方块变球实跑报告](../reports/baseline_peridyno_liu26.md) 给出 [插件](../../plugins/peridyno/) 构建与复跑命令。通过 `SPHBENCH_PERIDYNO_BIN` 和 `SPHBENCH_PERIDYNO_PROFILE` 选择无界面驱动与原生参数。也可在 IR 的 `external_baselines.peridyno.peridyno_liu26` 显式提供参数。
- 当前分支支持单阶段等质量纯流体，按上游提交定点提取 CUDA 核。可测形态、密度与速度，尚无黏度、张力的 SI 等效标定。外部立方体探针禁用主求解器专有压强和表面能。没有固体几何时 CCD 和翻转记 N/A。

---

#### 基线 4：`CPS` — Xie et al. (SIGGRAPH 2023，本地已复现仓库)

- **对应文献**：Tianyi Xie, Minchen Li, Yin Yang, Chenfanfu Jiang. *A Contact Proxy Splitting Method for Lagrangian Solid-Fluid Coupling*. ACM TOG (SIGGRAPH 2023), Vol. 42, No. 4, Art. 122（DOI `10.1145/3592115`）。
- [双软片与挡板实测](../reports/baseline_cps_xie23.md) 包含原文核对、[插件](../../plugins/cps/) 重建与复跑步骤、检查点一致性、分辨率和步长复核。构建脚本从给定的历史提交另建副本，只补基准 I/O 与外帧调度。通过 `SPHBENCH_CPS_BIN`、`SPHBENCH_CPS_REPO` 指向程序与源码，另需现行 CPU 程序作几何回放。
- 输入为固定粒子集合、P1 软体或固定壁、重力和静止支承。必须显式选择零表面张力臂，移动夹持、施加载荷、动态发射或流出不受支持。双边体积势、黏性校正和接触积分的差异详见运行映射。共享输入指纹不能单独证明本构相同。
- 用 `cps_xie23` 和 `cps_joint_control` 在旧方程内隔离两相分裂，另列 `cps_xie23_cfl` 的子步结果与 `cps_xie23_psd` 的投影结果。以当前方法的零张力臂和亲水臂隔离表面能与润湿。固定步和 CFL 两条原始代理中止记录均予保留。

---

#### 基线 5 · Probst 与 Teschner 的单相自由面

用 [probst24_free](../reports/baseline_probst24.md) 比较初始方块收圆、压力与密度。两档固定 SI 张力，分别关闭张力并减半步长。报告需披露有效面积、压力投影与停止条件。当前实现未覆盖该论文的摩擦、固壁和粒子弹性分支。

#### 基线 6 · Qiao 等的固定板润湿

用 [qiao26](../reports/baseline_qiao26.md) 同时控制液量、重力、给定平衡角和表面张力。分别报告表观角、液滴高度与相对静态解的质量分布偏差。越界停步或末帧无近壁样本时保留状态和有效覆盖时长。

#### 其他证据

[液桥吸力与断桥](../reports/baseline_bridge_reference.md)用于固定间隙的力学核验。[libWetCloth](../reports/baseline_wetcloth_fei18.md)保留作者原生离散，考察薄布吸液。两类实验均不列入同 IR 求解器性能表。各组可支持的结论见[证据表](../reports/baseline_evidence.md)。

## 2. 对比算例选型思路与场景分配空位

> **说明**：具体绑定哪几个最终算例，留待后续场景设计（特别是 Group 4 强双向弹毛细场景定型）时正式拍板。本节先明确**选例原则、建议数量规模**，并留出标准的**空位表**。

### 2.1 避免“刻意造假（non-contrived）”的四条选例原则

1. **现象源于日常真实物理，不设偏门陷阱**：不为了放大对手弱点去捏造反常识几何或极端病态初态；每个场景都应是一眼能看懂的自然物理现象（如液滴合并、射流冲软体、湿球碰撞粘连、水桥拉弯柔顺结构、海绵吸水挤水）。
2. **记录各方法适用的时间步与参数**。Sticky IPC 做多档黏附强度扫描，Jeske23 沿用论文复现参数或标定锚点，CPS 使用共同的网格、材料数组和初始条件，另列 CFL 与固定步结果。跨模型逐项披露本构和参数标度差异。
3. **每类对手只打最核心的一到两个问题，不凑数**：外部对比算例重精不重多。建议 **4 组外部基线合计对应 5–7 个干净有力的代表场景**，确保每个图都能在正文讲透机理、配齐定量曲线。
4. **对比失败或能力边界如实呈现**：对手没有流体质量或接触角定义时，相关指标统一写 `N/A`，不拿“我们有水、对方没水”硬算残液误差；重点对比双方**都有清晰物理定义**的共同观测量（如软体位移/恢复系数、界面形态、分离/粘连状态切换、自接触是否穿透翻转、墙钟与显存）。

### 2.2 四类对比方向与已选算例

| 对比方向与目标对手 | 建议例数 | 从什么角度设计/选算例最能自然凸显优势 | 已具备的现成基础 | 场景槽位（待锁定） | 计划观察的核心共同量与差异量 |
|---|---:|---|---|---|---|
| **方向 A · 刚壁/中尺度流体表面张力与润湿**<br>对手：`jeske23`、`akinci13` | 3–4 例（已有） | 验证咱们在纯流体和刚壁润湿上达到成熟 SPH 专用求解器的同级水准，同时展示基于物理量 γ, θ 的跨尺度参数透明性（无需为每个场景重调经验边界系数）。 | 已有 `jeske_sessile_calibration`、`jeske_covered_sphere`、`jeske_fluid_chain`、`jeske_water_bell` | **已基本封口**（视需要决定是否补 `standard` 同窗） | 接触角标定、包球尾流连通性、液叶展宽、水钟收缩、0 穿透复核、墙钟 |
| **方向 B · 自由面流体** | 1–2 例 | 先比较形态和密度，再做材料标定 | 方块变球 | [g1_cube_to_sphere](../reports/baseline_peridyno_liu26.md) | 球度、惯性轴比、峰值密度、步长和粒距敏感性 |
| **方向 C · 软体碰撞与黏附** | 1–2 例 | 以干态和法向黏附扫描建立对照，湿态另测桥质量 | 同网格双球 | [g3_wet_soft_balls_collision](../reports/baseline_sticky_ipc.md) | 恢复系数、分离、固固 CCD 和翻转。无液体时残液量记 N/A |
| **方向 D · CPS 两相与联合求解** | 2 例 | 以旧方程的两相和联合解测分裂效应，再以当前求解器的润湿开关测液桥驱动 | 挡板冲击与双片吸合 | [g3_dam_baffle、g3_elastocapillary_clumping](../reports/baseline_cps_xie23.md) | 挠度、尖端距、桥质量、接触时刻、实际覆盖时长和连续几何审计 |

---

## 3. 内部受控消融约定

正式进论文的内部消融优先在 `sphandipc_bench/suites/*.json` 中以**单变量受控套件**形式登记，由 `bench suite verify` 自动校对 SHA-256 指纹与允许变更的叶子字段（探索调参期仍可灵活试跑）。

### 3.1 常见内部消融开关

| 消融类型 | 典型臂名 | 改动开关（`varied_fields`） | 建议锁定的不变量（`expected_invariants`） | 回答什么物理问题 |
|---|---|---|---|---|
| **1. 关表面张力** | `no_surface_tension` | `physics.surface_tension` 设为 `0` | `solids_sha256`、`initial_liquid_sha256` | 液气界面张力与润湿共同贡献了多少形变、挂水、储水或聚拢？ |
| **2. 去亲疏水差异（中性润湿）** | `no_wetting` / `neutral_90` | `physics.equilibrium_angles.*` 统一为 `90°`（或切换 `input.surface_material`） | `solids_sha256`、`initial_liquid_sha256` | 在保留液气表面张力的前提下，亲疏水涂层本身（30° vs 90° vs 135°）对残液分配、包覆和拖力的净贡献是什么？ |
| **3. 干态软体对照** | `dry` / `dry_gravity` / `dry_motion` | 移除流体前缀，仅保留完全相同的软体网格与驱动 | `solids_sha256` | 液体存在前后，软体自身的纯重力/纯惯性运动基线是什么？（同时验证干态零干扰底线） |
| **4. 刚体锁定对照** | `rigid_*` | 将软体自由节点设为固定（或高刚度锁定），流体与外表面网格不变 | `initial_liquid_sha256` | 软体变形本身反过来对液路、断桥时刻、冲击力和滞留水量造成了多大改写？（双向耦合证据） |
| **5. 黏度对照** | `viscous` / `thick_liquid` vs `thin_liquid` | 仅改 `physics.nu` | `solids_sha256`、`initial_liquid_sha256` | 黏性耗散如何控制回弹抑制、液桥延迟断裂和指端挂液？ |

### 3.2 各层实验消融覆盖建议

- **Group 1–2（基础机理与中尺度流体）**：保留现有单变量消融（已跑完，后续重点补分辨率加密对照）。
- **Group 3（复杂软体湿接触）**：每例通常包含亲水 vs 疏水 vs 无表面张力 vs 干态/刚体（或黏度）的受控臂组合（已落实 14 臂）。
- **Group 4（极端大变形与双向弹毛细主图）**：每个正式入选正文的主图场景，建议配备 **1–2 条最直白的受控消融臂**：如 `no_surface_tension`（说明现象由表面张力/毛细驱动）以及按场景机理选配的 `dry`、`neutral_90` 或 `rigid`（说明双向软体耦合或亲疏水涂层的作用）。

---

## 4. 分辨率加密对照约定

目前论文尚缺跨分辨率全窗收敛证据。正式出图前，建议按以下口径补齐加密对照：

1. **固定物理量**：加密时保持几何尺寸（m）、初始液量（kg）、物理膜厚/缝宽（m）、材料参数（ρ₀, μ, γ, θ, E, ν）、边界驱动轨迹与物理观察时长（s）不变，只缩小粒子间距 `dx`（以及必要的软体网格尺寸和外层步长 `dt`）。
2. **档位选择**：
   - 在 **Group 1、Group 2、Group 3 和 Group 4 各自最核心的代表场景**（共选约 4–6 个关键场景）上完成至少两档（`base` + `standard`），基础机理校准（如静滴接触角、方块变球 Laplace 压差或涂层互换）视情况补到三档（`base` / `standard` / `fine`）。
   - 具体选哪几个场景做全窗加密，与 Group 4 主图定型同步拍板。
3. **核查重点**：
   - **核心趋势不翻转**：加密后，主要定性排序与物理结论（如亲水 > 中性 > 疏水、开张力 > 关张力、稠液粘住 vs 稀液弹开、毛细吸合发生与否）应保持一致；若出现翻转，先停下来退回最小复例查物理根因。
   - **如实记录误差与成本**：汇总表同时列出各档分辨率的粒子数、四面体数、最窄液膜/液颈跨过的粒子层数、关键定量指标（表观角、压差、残液比例、最大挠度）随加密的变化范围，以及单卡 RTX 4090 的墙钟和 `gpu_peak_bytes`。

---

## 5. 工程实现与核对清单

每个外部基线插件开发完毕、每组正式对照或消融跑完后，可按以下清单逐项核对；如有特殊例外情况，在对应报告中如实说明。

### 5.1 外部插件代码核对（每个 `plugins/<name>/`）
- [ ] `bench solvers check <solver_id>` 正常返回，包含版本信息、后端硬件及可执行文件/脚本 SHA-256。
- [ ] 缺失环境或路径配置错误时，报错信息能明确指明需设置的环境变量或 `local_paths.json` 键名。
- [ ] 在**安装插件**和**卸载插件**两种环境下运行 `python -m pytest -q` 均通过（确保核心框架不依赖任何可选插件）。
- [ ] 插件自带最小冒烟测试（短窗即可），能跑通 `prepare_input -> run -> export_standard_trajectory -> measure -> preview`。
- [ ] 传入不支持的物理特性（如给纯流体基线传软体四面体，或给 Sticky IPC 传未声明参数）时，明确抛出 `ValueError`。
- [ ] `native_raw/parameter_mapping.json`、`cost.json` 与 `standard_trajectory/` 字段完整，不支持的能力在 `capabilities()` 中标为 `False` 并在汇总表显示 `N/A`。

### 5.2 公平性与运行核对（每组套件对比）
- [ ] `bench suite verify <suite>` 通过，允许变化字段均显式登记，公共几何/液体 SHA-256 指纹一致。
- [ ] 主求解器（`sphipc_cuda` / `sphipc_cpu`）每条正式轨迹运行前通过 `--contact-health` 初态体检，运行后通过 `--audit-material-geometry` 独立复核达到 **0/0/0**（流固 CCD 0、固固 CCD 0、四面体翻转 0）；含发射/流出算例同时满足 `spawn_clearance_failures = 0` 且质量账守恒。
- [ ] 外部基线（如 `sticky_ipc`）完成约定的参数标定或多档扫描，并在报告中如实披露尝试与扫描结果。
- [ ] 若某次运行因超时或数值瓶颈提前停止，以 `partial` 如实记录 `last_accepted_time` 与停止原因，不伪装成全窗完成。

### 5.3 证据归档与仓库清洁核对
- [ ] 通过 `bench compare` 在共同物理时间窗内输出同视角、同物理尺度、同色标量程的对比图板（PNG）、定量曲线（PNG/CSV）与汇总指标表（MD/CSV）。
- [ ] 在 `docs/reports/` 下形成独立复现与对比报告，写明复现命令、环境版本/commit SHA 与关键结论。
- [ ] 保持仓库清洁：轻量化 PNG、CSV、JSON 索引与 Markdown 报告进 Git；MP4 视频、原始轨迹 NPY/PLY/OBJ 与大型二进制缓存留在本地 `runs/` 或仓外 `showcase_videos/`，不提交进 Git。
