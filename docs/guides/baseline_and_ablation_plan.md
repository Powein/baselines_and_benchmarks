# 外部基线复现与受控消融实施方案

> **文档定位**：本文档是 `sphandipc_bench` 开展**外部基线复现、内部物理消融与分辨率加密对照**的工程执行说明。后续新增插件、配置对比套件、跑正式实验和写报告时，均按本文档的接口、路径和验收标准落地。
> 相关文档：[算例总目录与基线能力对比](benchmarks.md) · [运行与扩展手册](workflow.md) · [系统架构与 Benchmark IR v2](architecture.md)

本文档只解决四件具体的工程事：
1. **外部基线怎么接**：明确要复现的 4 组外部求解器（SPlisHSPlasH、PolyFEM、PeriDyno、本地 CPS 仓库）分别如何安装、配置路径、封装成插件并做到同条件公平运行；
2. **对比算例怎么选**：给每个外部基线先留好场景空位，说明大概配几个例子、从什么物理角度设计算例才能自然凸显优势而不显得刻意；
3. **内部开关消融与分辨率加密怎么做**：统一自己求解器内部开关对照（干态、关张力、去润湿差、刚体、黏度、P1/P2）以及粗/中/细加密对比的配法；
4. **怎么算真正做完**：给出逐项可勾选的软件工程验收清单，确保每组结果都能稳定复现、如实披露并直接进论文。

---

## 1. 外部基线复现清单与插件工程规格

### 1.1 统一的插件架构规范

所有外部求解器**一律不改 `src/sphbench/` 核心流程、不污染主 `.venv` 依赖**，统一采用与 `plugins/splishsplash/` 相同的可选插件模式：

```text
sphandipc_bench/
└── plugins/
    ├── splishsplash/          # 已完成：jeske23, akinci13
    ├── polyfem/               # 待开发：sticky_ipc (Fang et al., IEEE TVCG 2024)
    ├── peridyno/              # 待开发：peridyno_liu26 (Liu et al., SIGGRAPH 2026)
    └── cps/                   # 待开发：cps_xie23 (Xie et al., SIGGRAPH 2023，对接本地仓库)
```

每个插件必须遵守以下 6 条基本工程约定：
1. **独立注册**：在 `plugins/<name>/pyproject.toml` 的 `[project.entry-points."sphbench.adapters"]` 注册 `solver_id`，继承 `sphbench.adapters.SolverAdapter` 并实现全部抽象方法（见 [SolverAdapter 契约](benchmarks.md#32-solveradapter-接口契约)）。
2. **环境与路径隔离**：外部可执行文件或独立 Python/conda 环境路径，统一通过环境变量 `SPHBENCH_*` 或仓库根目录被 `.gitignore` 忽略的 `local_paths.json` 传入（环境变量优先）；禁止在代码里硬编码本机绝对路径。
3. **版本指纹留痕**：`check_available()` 必须实际探测外部程序可用性，并返回版本号、后端硬件、可执行文件/worker 脚本的 SHA-256（若对接本地源码仓库，同时记录 `git rev-parse HEAD` 和工作区是否干净）；缺失依赖时抛出清晰的配置指引。
4. **参数透明映射**：`prepare_input()` 必须校验 Benchmark IR v2，遇到自身不支持的物理项直接 `raise ValueError`（绝不静默丢弃），并把“SI 原生参数 → 外部求解器参数”的完整对照写入 `native_raw/parameter_mapping.json`。
5. **成本与原件留存**：`run()` 保留原生配置文件、标准输出/错误日志与原始帧于 `native_raw/`，并写出 `cost.json`（含 `exit_code`、`wall_time_s`、`outer_frames`、`ms_per_outer_frame`、`peak_ram_mib`、`peak_vram_mib`）。
6. **诚实能力声明**：`capabilities()` 按真实物理能力填布尔值；对方不具备流体、密度、连续 CCD 或四面体翻转审计时填 `False`，下游汇总表自动显示 `N/A`，不得用 `0` 冒充。

---

### 1.2 四组外部基线接入规格

#### 基线 1：`SPlisHSPlasH` — Jeske et al. (2023/2024) & Akinci et al. (2013)

- **对应文献**：
  - Jeske et al., *Implicit Surface Tension for SPH Fluid Simulation*, ACM TOG 43(1), 2023 online / SIGGRAPH 2024 (`10.1145/3631936`)
  - Akinci et al., *Versatile Surface Tension and Adhesion for SPH Fluids*, ACM TOG 32(6), SIGGRAPH Asia 2013 (`10.1145/2508363.2508395`)
- **当前状态**：**已完成并实跑验收**（[搭建报告](../reports/baseline_jeske23_setup.md) · [双向对齐](../reports/baseline_jeske23_alignment.md) · [长窗对照](../reports/baseline_jeske23_long_window.md)）。
- **工程位置与配置**：`plugins/splishsplash/`，注册 `jeske23` 与 `akinci13`，路径键 `SPHBENCH_SPLISHSPLASH_PYTHON` / `splishsplash_python`（指向含 `pysplishsplash==3.0.0` 的独立 venv）。
- **后续维护范围**：保持现有 68 项测试通过（卸载插件时核心测试不报错）；若后续新增刚壁或自由面算例需要对照，直接复用现有插件和 `external_baselines.splishsplash` 字段即可，不另起新轮子。

---

#### 基线 2：`PolyFEM` — Fang et al. (IEEE TVCG 2024, Sticky IPC)

- **对应文献**：Yu Fang, Minchen Li, Yadi Cao, Xuan Li, Joshuah Wolper, Yin Yang, Chenfanfu Jiang. *Augmented Incremental Potential Contact for Sticky Interactions*. IEEE TVCG, Vol. 30, No. 8, pp. 5596–5608, 2024（DOI `10.1109/TVCG.2023.3295656`）。
- **上游代码**：`https://github.com/polyfem/polyfem`（集成 `https://github.com/ipc-sim/ipc-toolkit` 的法向/切向黏附势）。
- **当前状态**：**待实现（核心软体侧外部基线）**。
- **插件设计与部署**：
  - 目录与入口：`plugins/polyfem/`，注册 `solver_id = "sticky_ipc"`。
  - **首选运行方式（独立二进制）**：调用预编译或本地编译的 `PolyFEM_bin`（Windows 为 `PolyFEM_bin.exe`，可从 PolyFEM GitHub Actions 下载对应平台产物或本地 CMake 编译），通过 `SPHBENCH_POLYFEM_BIN` 或 `local_paths.json` 中的 `polyfem_bin` 配置。优势是完全不污染 Python 环境，Windows/Linux 通用。
  - **备选运行方式**：独立 conda 环境中的 `polyfempy`（`conda install -c conda-forge polyfempy`），通过 `SPHBENCH_POLYFEM_PYTHON` / `polyfem_python` 配置，经独立 worker 子进程运行。
- **输入转换规范（IR v2 → PolyFEM JSON）**：
  - **几何与节点映射**：仅转换固体四面体网格与边界。当对照套件的基线臂包含流体槽位时，适配器需自动剥离液体槽位前缀、保留全部固体四面体与节点编号顺序，确保与主求解器干态臂共享完全一致的 `solids_sha256`（不得重新剖分或更改质量分布）。
  - **弹性本构与边界**：将 IR v2 的 `young_Pa`、`poisson`、`density_kg_m3` 映射为对应 Neo-Hookean 材料；原样迁移初始速度、重力、固定节点（`fixed`）与受驱支承轨迹（`prescribed_supports`）。
  - **黏附参数配置与多档扫描**：由于 Sticky IPC 没有物理表面张力 γ 与平衡接触角 θ，必须由算例或套件在 `external_baselines.polyfem.sticky_ipc` 显式提供参数块，映射到 PolyFEM JSON：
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
  - **公平性硬约束**：正式对比**禁止只跑单组随手填的黏附参数**，须对 Sticky IPC 至少做**低 / 中 / 高三档 `adhesion_strength`（及合理范围的 `dhat_a`）参数扫描**，证明无论怎么调大假胶水强度，都无法复现真实液体的液桥拉丝、断桥留液与质量转移，彻底堵死“把对手参数调弱”的质疑。
- **输出转换与能力声明**：
  - 从 PolyFEM 输出的逐帧 VTU/MESH/节点位移序列提取全部固体节点位置（及可选速度），按 `write_trajectory` 写入 `standard_trajectory/`（`counts.liquid_slots = 0`）。
  - `capabilities()`：`fluid=False, rigid_fixed=True, elastic=True, p2p0=False, wetting=False, prescribed_contact_angle=False, prescribed_supports=True, applied_loads=True, emitter_outflow=False, native_audit=False, continuous_ccd=False, density=False, velocities=True, peak_vram=False`（若 PolyFEM 导出自身 IPC 审计日志，可在 `native_raw/` 留档，框架侧默认运行线性四面体端点 `det F` 检查）。
- **已知注意事项**：
  - 注意检查 PolyFEM 导出网格的顶点顺序是否与输入 `.msh`/`.mesh` 一一对应（必要时保存索引映射表并在单测中用 2 个四面体刚体平移/碰撞验证节点序无错位）。
  - 注意确认 PolyFEM 在大变形撞击下的步长 `dt` 与外层帧率对齐，导出帧必须精确落在共同观察时钟上。

---

#### 基线 3：`PeriDyno` — Liu et al. (SIGGRAPH 2026)

- **对应文献**：Shusen Liu, Yuzhong Guo, Lixin Ren, Ying Qiao, Xiaowei He. *A Nonlocal Unified Variational Framework for Free Surface Flows*. ACM SIGGRAPH 2026（DOI `10.1145/3799902.3811196`）。
- **上游代码**：`https://github.com/peridyno/peridyno`（C++/CUDA）。
- **当前状态**：**待实现（2026 最新自由面粒子变分流体基线）**。
- **插件设计与部署**：
  - 目录与入口：`plugins/peridyno/`，注册 `solver_id = "peridyno_liu26"`。
  - 编译并锁定上游仓库特定 commit SHA（将构建参数与 commit 记录在后续报告的 `PROVENANCE.md` 中），通过 `SPHBENCH_PERIDYNO_BIN` 或 `local_paths.json` 中的 `peridyno_bin` 指向独立无界面 CLI 驱动可执行文件（或 Python 入口 `SPHBENCH_PERIDYNO_PYTHON`）。
- **输入转换规范**：
  - 仅接收纯自由面流体（或 PeriDyno 原生支持的简单刚壁）算例；遇到四面体软体、涂层接触角或不支持的发射/流出时直接报错拒绝。
  - 从 IR v2 导出初始粒子位置、初速、粒距 `dx`、参考密度 `rho0`、重力与总物理时钟；表面张力与体/剪黏度等上游特有参数必须在算例的 `external_baselines.peridyno.peridyno_liu26` 显式声明并记录到 `parameter_mapping.json`。
- **输出转换与能力声明**：
  - 逐帧读取 PeriDyno 导出的粒子位置（及可选速度、密度）写入 `standard_trajectory/`，同时记录 GPU 峰值显存（如 CLI 可采集）或 CPU 峰值内存到 `cost.json`。
  - `capabilities()`：`fluid=True, rigid_fixed=True, elastic=False, p2p0=False, wetting=False, prescribed_contact_angle=False, prescribed_supports=False, applied_loads=False, emitter_outflow=False, native_audit=False, continuous_ccd=False, density=False, velocities=True, peak_vram=True`（若不支持显存统计则填 `False`）。
- **对比定位**：仅用于自由面强表面张力/高黏度流体对比，说明咱们在纯自由面粒子动力学上与 2026 最新单步变分方法可比，同时凸显对方不具备三维软体 FEM、涂层接触角和 IPC 无穿透能力。

---

#### 基线 4：`CPS` — Xie et al. (SIGGRAPH 2023，本地已复现仓库)

- **对应文献**：Tianyi Xie, Minchen Li, Yin Yang, Chenfanfu Jiang. *A Contact Proxy Splitting Method for Lagrangian Solid-Fluid Coupling*. ACM TOG (SIGGRAPH 2023), Vol. 42, No. 4, Art. 122（DOI `10.1145/3592115`）。
- **代码来源**：**对接负责人本机已独立复现的 CPS 代码仓库**（不将 CPS 源码直接合入 `sphandipc_bench`，保持仓库独立）。
- **当前状态**：**待对接本地仓库**。
- **插件设计与部署**：
  - 目录与入口：`plugins/cps/`，注册 `solver_id = "cps_xie23"`。
  - 路径配置：通过 `SPHBENCH_CPS_BIN`（或 `local_paths.json` 中的 `cps_bin`）指向本地 CPS 仓库构建的可执行程序或启动脚本；可选 `SPHBENCH_CPS_REPO` 记录源码目录以便 `check_available()` 自动采集 commit SHA 和干净状态。
- **输入转换与对齐要求（接入时与本地仓库核对后补齐具体字段）**：
  - 必须原样输入与 `sphipc_cuda` 完全相同的初始流体粒子（锁定 `initial_liquid_sha256`）与 P1 四面体网格（锁定 `solids_sha256`）、材料弹性参数（`young_Pa`、`poisson`、`density_kg_m3`）、流体参考密度 `rho0`、黏度、重力、边界驱动轨迹、外层步长与观察窗。
  - 若本地 CPS 仅支持 P1 四面体，套件对比中主求解器必须使用**同网格 P1 臂**对齐。
  - 记录本地 CPS 的 SPH 压力刚度/状态方程、代理接触分裂步长、IPC `dhat` / 刚度等配置于 `native_raw/parameter_mapping.json`，保证复查透明。
- **输出转换与能力声明**：
  - 逐帧读回流体粒子与四面体节点位置（及可选速度、密度）写入 `standard_trajectory/`，并保存墙钟与峰值内存/显存到 `cost.json`。
  - `capabilities()`：`fluid=True, rigid_fixed=True, elastic=True, p2p0=False, wetting=False, prescribed_contact_angle=False, prescribed_supports=True, applied_loads=True, emitter_outflow=False, native_audit=False, continuous_ccd=False, density=True, velocities=True, peak_vram=False`（按本地 CPS 实际支持的发射、GPU 显存与 CCD 审计能力如实更新对应项）。
- **对比定位**：展示同样具备 SPH + FEM + IPC 无穿透底座时，“无表面张力/无亲疏水润湿 + 接触代理时间分裂”与“含变形壁面润湿 + 单步无分裂联合隐式”在大变形软体上的物理差异（挂液、残液归属、液桥粘连、毛细驱动形变）与步长/耦合稳定性差异。

---

## 2. 对比算例选型思路与场景分配空位

> **说明**：具体绑定哪几个最终算例，留待后续场景设计（特别是 Group 4 强双向弹毛细场景定型）时正式拍板。本节先明确**选例原则、建议数量规模**，并留出标准的**空位表**。

### 2.1 避免“刻意造假（non-contrived）”的四条选例原则

1. **现象源于日常真实物理，不设偏门陷阱**：不为了放大对手弱点去捏造反常识几何或极端病态初态；每个场景都应是一眼能看懂的自然物理现象（如液滴合并、射流冲软体、湿球碰撞粘连、水桥拉弯柔顺结构、海绵吸水挤水）。
2. **让对手跑在它最擅长的合理条件上**：给对手调好稳定步长与合理参数（Sticky IPC 做多档黏附强度扫描；Jeske23 沿用其论文复现参数或标定锚点；CPS 与我们用同网格同材料同初始条件），不靠“饿死步长”或“调弱参数”赢对比。
3. **每类对手只打最核心的一到两个问题，不凑数**：外部对比算例重精不重多。建议 **4 组外部基线合计对应 5–7 个干净有力的代表场景**，确保每个图都能在正文讲透机理、配齐定量曲线。
4. **对比失败或能力边界如实呈现**：对手没有流体质量或接触角定义时，相关指标一律写 `N/A`，不拿“我们有水、对方没水”硬算残液误差；重点对比双方**都有清晰物理定义**的共同观测量（如软体位移/恢复系数、界面形态、分离/粘连状态切换、自接触是否穿透翻转、墙钟与显存）。

### 2.2 四类对比方向与场景空位表（待场景设计阶段填实）

| 对比方向与目标对手 | 建议例数 | 从什么角度设计/选算例最能自然凸显优势 | 已具备的现成基础 | 场景槽位（待锁定） | 计划观察的核心共同量与差异量 |
|---|---:|---|---|---|---|
| **方向 A · 刚壁/中尺度流体表面张力与润湿**<br>对手：`jeske23`、`akinci13` | 3–4 例（已有） | 验证咱们在纯流体和刚壁润湿上达到成熟 SPH 专用求解器的同级水准，同时展示基于物理量 γ, θ 的跨尺度参数透明性（无需为每个场景重调经验边界系数）。 | 已有 `jeske_sessile_calibration`、`jeske_covered_sphere`、`jeske_fluid_chain`、`jeske_water_bell` | **已基本封口**（视需要决定是否补 `standard` 同窗） | 接触角标定、包球尾流连通性、液叶展宽、水钟收缩、0 穿透复核、墙钟 |
| **方向 B · 自由面强表面张力与高黏度变分流体**<br>对手：`peridyno_liu26` | 1–2 例 | 选最纯粹的自由面强表面张力/高黏度动力学场景（如自由液滴合并、方块变球或自由双射流），客观证明咱们的单步联合隐式求解器在纯自由面流体上不弱于 2026 最新变分粒子法；随后顺理成章转入对方做不到的三维软体润湿与自接触场景。 | 已有 `g1_cube_to_sphere`、`g1_droplet_coalescence`、`g2_colliding_jets` 可直接候选 | `[待填 Slot B-1]`<br>`[待填 Slot B-2（可选）]` | 球度/惯性轴比、液颈生长半径、Laplace 压差、形态平滑度、墙钟与显存 |
| **方向 C · 湿软体粘连与毛细拉合 vs 纯固体假胶水**<br>对手：`sticky_ipc`（PolyFEM，低/中/高多档扫描） | 2 例 | 选**两个软体靠中间一层真实液膜/液桥产生粘连、吸合或拉扯**的场景：展示 Sticky IPC 只能在接触距离内靠固定阈值硬粘（无液桥拉丝断滴、无黏度/液量依赖、无法把水留给亲水侧），而真实液体自然实现“薄液弹开 vs 稠液拉丝粘住”或“液桥拉弯软体并断桥留液”。 | 已有 `g3_wet_soft_balls_collision` 高度契合第 1 例；第 2 例留给未来 Group 4 弹毛细/多软球场景 | `[待填 Slot C-1]`（强候选：`g3_wet_soft_balls_collision`）<br>`[待填 Slot C-2]`（留给 Group 4 软体湿粘/毛细吸合） | 碰撞恢复系数/最小间距/黏连与否、软体尖端位移、0 穿透/0 翻转（双方共同）；液桥寿命与残液归属（本文独有，对方标 `N/A`） |
| **方向 D · 大变形流固 IPC：无表面张力/时间分裂 vs 润湿/单步联合**<br>对手：`cps_xie23`（本地仓库） | 2 例 | 选**流固耦合强烈、表面张力和润湿能实质改写软体受力或变形**的场景：1 个高速/复杂几何流固冲击或高压缩海绵排液场景 + 1 个由毛细/润湿主导宏观软体变形的双向弹毛细场景；直观展示去掉表面张力与润湿后，挂水、储水、拖拽挠度或毛细吸合完全消失，同时对比时间分裂与单步联合隐式的耦合稳定性与步长表现。 | 已有 `g3_armadillo_water_jet`、`g3_armadillo_dip_lift`、`g4_sponge_squeeze` 可选其一；另留 1 槽给 Group 4 双向弹毛细场景 | `[待填 Slot D-1]`（强候选：Group 3/4 已有软体场景其一）<br>`[待填 Slot D-2]`（留给 Group 4 双向弹毛细主导场景） | 软体最大挠度/形变、孔内或壁面滞留水量、流体冲量、最大稳定步长与拒步率、0/0/0 几何审计 |

---

## 3. 内部受控消融规范

内部消融全部在 `sphandipc_bench/suites/*.json` 中以**单变量受控套件**形式登记，由 `bench suite verify` 自动校对 SHA-256 指纹与允许变更的叶子字段，禁止手工改参数跑野实验。

### 3.1 六类标准内部消融开关

| 消融类型 | 典型臂名 | 改动开关（`varied_fields`） | 必须锁定的不变量（`expected_invariants`） | 回答什么物理问题 |
|---|---|---|---|---|
| **1. 关表面张力** | `no_surface_tension` | `physics.surface_tension` 设为 `0` | `solids_sha256`、`initial_liquid_sha256` | 液气界面张力与润湿共同贡献了多少形变、挂水、储水或聚拢？ |
| **2. 去亲疏水差异（中性润湿）** | `no_wetting` / `neutral_90` | `physics.equilibrium_angles.*` 统一为 `90°`（或切换 `input.surface_material`） | `solids_sha256`、`initial_liquid_sha256` | 在保留液气表面张力的前提下，亲疏水涂层本身（30° vs 90° vs 135°）对残液分配、包覆和拖力的净贡献是什么？ |
| **3. 干态软体对照** | `dry` / `dry_gravity` / `dry_motion` | 移除流体前缀，仅保留完全相同的软体网格与驱动 | `solids_sha256` | 液体存在前后，软体自身的纯重力/纯惯性运动基线是什么？（同时验证干态零干扰红线） |
| **4. 刚体锁定对照** | `rigid_*` | 将软体自由节点设为固定（或高刚度锁定），流体与外表面网格不变 | `initial_liquid_sha256` | 软体变形本身反过来对液路、断桥时刻、冲击力和滞留水量造成了多大改写？（双向耦合证据） |
| **5. 黏度对照** | `viscous` / `thick_liquid` vs `thin_liquid` | 仅改 `physics.nu` | `solids_sha256`、`initial_liquid_sha256` | 黏性耗散如何控制回弹抑制、液桥延迟断裂和指端挂液？ |
| **6. 单元阶次对照（按需）** | `*_p1` vs `*_p2` | 同节点网格开启 `p1_subcells=true` vs P2/P0 宏元 | 节点坐标与外表面三角面哈希一致 | 在弯曲或近不可压大变形场景中，P2/P0 相对 P1 是否显著缓解体积/弯曲锁死，成本代价是多少？ |

### 3.2 各层实验消融覆盖要求

- **Group 1–2（基础机理与中尺度流体）**：保留现有全部单变量消融（已跑完，主要补齐分辨率加密对照）。
- **Group 3（复杂软体湿接触）**：每例必须至少保留“亲水 vs 疏水 vs 无表面张力 vs 干态/刚体（或黏度）”的受控臂组合（已落实 14 臂）。
- **Group 4（极端大变形与双向弹毛细主图）**：每个正式入选正文的主图场景，**必须至少配备 2 条受控消融臂**：① `no_surface_tension`（证明现象确实由表面张力/毛细驱动）和 ② `dry` 或 `neutral_90` / `rigid`（按场景机理选择最直白的一个对照，证明双向软体耦合或亲疏水涂层的决定性作用）。

---

## 4. 分辨率加密对照规范

目前论文尚缺跨分辨率全窗收敛证据。正式出图前，须按以下统一工程口径补齐加密对照：

1. **严格固定物理量**：加密时**完全固定**几何尺寸（m）、初始液量（kg）、物理膜厚/缝宽（m）、材料参数（ρ₀, μ, γ, θ, E, ν）、边界驱动轨迹与物理观察时长（s），**只缩小粒子间距 `dx`（以及必要的软体网格尺寸和外层步长 `dt`）**。
2. **档位选择**：
   - 至少在 **Group 1、Group 2、Group 3 和 Group 4 各自最核心的代表场景**（共选 4–6 个关键场景）上完成至少两档（`base` + `standard`），其中基础机理校准（如静滴接触角、方块变球 Laplace 压差或涂层互换）补到三档（`base` / `standard` / `fine`）。
   - 具体选哪 4–6 个场景做全窗加密，与 Group 4 主图定型同步拍板。
3. **核查标准**：
   - **硬底线（趋势不翻转）**：加密后，所有核心定性排序与物理结论（例如亲水 > 中性 > 疏水、开张力 > 关张力、稠液粘住 vs 稀液弹开、毛细吸合发生与否）必须保持一致；若出现翻转，立即停下退回最小复例查物理根因。
   - **诚实记录误差与成本**：汇总表必须同时列出各档分辨率的粒子数、四面体数、最窄液膜/液颈实测跨过的粒子层数、关键定量指标（如表观角、压差、残液比例、最大挠度）随加密的变化范围，以及单卡 RTX 4090 的墙钟和 `gpu_peak_bytes`。

---

## 5. 工程实现与验收检查清单

每个外部基线插件开发完毕、每组正式对照或消融跑完后，按以下清单逐项打勾验收；未全部通过不得写入论文正文数据表。

### 5.1 外部插件代码验收（每个 `plugins/<name>/` 独立过关）
- [ ] `bench solvers check <solver_id>` 正常返回，包含版本信息、后端硬件及可执行文件/脚本 SHA-256。
- [ ] 缺失环境或路径配置错误时，报错信息能明确指明需设置的环境变量或 `local_paths.json` 键名。
- [ ] 在**安装插件**和**卸载插件**两种环境下运行 `python -m pytest -q` 全部通过（确保核心框架不依赖任何可选插件）。
- [ ] 插件自带最小冒烟测试（几毫秒到几十毫秒短窗），能跑通 `prepare_input -> run -> export_standard_trajectory -> measure -> preview`。
- [ ] 传入不支持的物理特性（如给纯流体基线传软体四面体，或给 Sticky IPC 传未声明参数）时，明确抛出 `ValueError`，不静默跳过。
- [ ] `native_raw/parameter_mapping.json`、`cost.json` 与 `standard_trajectory/` 字段完整，不支持的能力在 `capabilities()` 中标为 `False` 并在汇总表显示 `N/A`。

### 5.2 公平性与运行验收（每组套件对比过关）
- [ ] `bench suite verify <suite>` 零报错，所有允许变化字段均显式登记，公共几何/液体 SHA-256 指纹锁死。
- [ ] 主求解器（`sphipc_cuda` / `sphipc_cpu`）每条正式轨迹运行前通过 `--contact-health` 初态体检，运行后通过 `--audit-material-geometry` 独立复核达到 **0/0/0**（流固 CCD 0、固固 CCD 0、四面体连续翻转 0）；含发射/流出算例同时满足 `spawn_clearance_failures = 0` 且质量账守恒。
- [ ] 外部基线（尤其 `sticky_ipc`）完成约定的参数标定或多档扫描，并在报告中完整披露全部尝试与扫描档位，不挑选隐藏不利组。
- [ ] 如任何运行因超时或数值瓶颈提前停止，必须以 `partial` 如实记录 `last_accepted_time` 与停止原因，不得伪装成全窗完成。

### 5.3 证据归档与仓库清洁验收
- [ ] 通过 `bench compare` 在共同物理时间窗内输出同视角、同物理尺度、同色标量程的对比图板（PNG）、定量曲线（PNG/CSV）与汇总指标表（MD/CSV）。
- [ ] 在 `docs/reports/` 下形成独立复现与对比报告，写明精确复现命令、环境版本/commit SHA 与关键结论。
- [ ] 严格遵守仓库约定：轻量化 PNG、CSV、JSON 索引与 Markdown 报告进 Git；**MP4 视频、原始轨迹 NPY/PLY/OBJ 与大型二进制缓存留在本地 `runs/`，绝不提交进 Git**。
