# 01 · `sphandipc_bench` 需求分析与系统架构设计规格

> **目标读者**：项目负责人与负责落地的 Code Agent。  
> **配套文档**：[02_emitter_outflow_solver_spec.md](02_emitter_outflow_solver_spec.md) · [03_benchmark_catalog_and_baselines.md](03_benchmark_catalog_and_baselines.md) · [04_code_agent_prompts.md](04_code_agent_prompts.md)

Phase 1 的可执行命令、实际目录和字段见[运行与扩展手册](05_phase1_workflow.md)。下列大算例的清单和 IR JSON 为后续扩展示例。

---

## 1. 背景与核心目标

### 1.1 现有痛点
[`sphandipc`](../../sphandipc/README.md) 的核心联合隐式求解器（`joint_operator_reference`、P2/P0 全域防翻转、流固与固固 IPC、显式 `--backend cuda`）与原生数组接口（`ASSET_DIR/*.bin` + `RUN_DIR/*.ini/*.txt`）已经具备高可靠性，但现有上层算例脚本（`sphandipc/benchmarks/wet_contact_visual/`）存在四个结构性短板：
1. **无外部 3D 资产管线**：所有几何靠代码手写生成，无法低成本接入 Stanford Armadillo、Bunny、花瓣、逼真青蛙舌/猎物等复杂网格并自动完成归一化、四面体化（P1/P2）和贴壁流体初始化。
2. **算例脚本烟囱化**：不同算例各自维护不同的输入格式、阶段驱动、产出目录、指标表和渲染脚本，新增算例或消融实验成本极高。
3. **缺少求解器无关的基准契约**：现有构造与 `sphipc_next` 紧耦合，无法让 `REIMPL/` 中已复现及后续复现的外部图形学基线运行在同一份标准算例上并输出同口径交付物。
4. **缺少统一的快速可视化与 Review 序列流水线**：跑完大批消融与新算例后，难以快速用一致视角扫图判断物理行为，也缺少直接供 ParaView / Polyscope / Blender / Houdini 复查的标准化几何序列。

### 1.2 核心设计目标
1. **独立仓库、零侵入主仓**：`sphandipc_bench/` 与 `sphandipc/` 并列，通过 CLI 外部调用主求解器与外部基线，**不破坏 `sphandipc` 现有 41 项 CTest**。
2. **严格受控的单变量对比**：内置输入指纹（SHA-256）与受控变量 diff 校验，确保消融组与跨求解器对比中，除声明更改的变量外，其余几何、初始粒子、涂层、驱动与时钟完全一致。
3. **求解器无关的基准中间表示（Benchmark IR v2）**：所有算例均编译为一套 SI 制、文档化的标准算例包；`sphipc_next` 只是内置的首个 `SolverAdapter`，所有外部基线地位平等。
4. **两级留存 + 双轨可视化**：默认完整留存原生仿真全程（硬盘充裕，保留完整科学证据链）并导出跨求解器通用标准轨迹；每次运行自动产出**快速直观示意图（多视角关键帧拼图 PNG + 预览 MP4）**，并支持一键导出图形学社区标准的 **Review 几何序列（`.ply` 粒子 + `.obj`/`.vtu` 实体网格）**。
5. **本地 + `lab-gpu` 双端友好**：严格遵守 Git 二进制入库红线（只入库轻清单和代码），资产与环境可按 `manifest.json` 确定性重建或跨机同步。

---

## 2. 六层系统架构

```mermaid
flowchart TD
    A["1. Asset Layer<br/>assets/manifest.json + 预处理管线<br/>(归一化 / 修复 / P1-P2四面体化 / 涂层分区 / SDF流体采样)"] --> B
    B["2. Case & Suite Layer<br/>cases/ (16类算例定义) + suites/ (消融与对比矩阵)<br/>单变量受控校验 + SHA-256 指纹"] --> C
    C["3. Benchmark IR v2<br/>标准 SI 算例包: case.json + input/*.bin + stages/emitters/cameras/probes"] --> D1
    C --> D2
    C --> D3
    D1["4a. Native Adapter<br/>sphipc_next (CPU / CUDA)"] --> E
    D2["4b. Internal Ablation<br/>参数覆写 / 干 / 无润湿 / P1 / 刚软"] --> E
    D3["4c. External Baseline Adapters<br/>REIMPL/: CPS / Sticky IPC / Akinci / Jeske / Probst / Liu"] --> E
    E["5. Unified Run Store<br/>runs/suite/batch/case/arm/solver/res/run_id/<br/>native_raw/ + standard_trajectory/ + audit/cost/summary"] --> F1
    E --> F2
    E --> F3
    F1["6a. Metrics & Audit<br/>通用指标 + 算例插件指标 + 跨组汇总表/曲线"]
    F2["6b. Fast Schematic Preview<br/>自动多视角关键帧 PNG + 预览 MP4"]
    F3["6c. Review Sequence & Render<br/>一键导出 PLY/OBJ/VTU 序列 + 可选 Blender Cycles"]
```

---

## 3. 资产层设计规格（Asset Registry & Preprocessing）

### 3.1 存储与双端同步约定
- **Git 跟踪文件**：`assets/manifest.json`（资产注册表）与 `src/sphbench/assets/`（预处理与校验代码）。
- **Git 忽略目录**：`assets/raw/`（原始网格文件）、`assets/processed/`（确定性生成的标准网格缓存）。
- **路径覆盖**：支持环境变量 `SPHBENCH_ASSETS_ROOT`（或 `local_paths.json`）指向本机或 `lab-gpu` 上的共享大盘目录；未设置时默认使用 `<repo>/assets/`。
- **确定性原则**：给定 `assets/raw/<id>/...`（通过 SHA-256 校验）与 `manifest.json` 中的预处理参数，任何机器运行 `bench assets prepare <id>` 必须产出一致的归一化表面网与体网格（若四面体化工具因平台存在浮点微小差异，缓存目录支持直接整体 rsync/robocopy 同步并在 `processed/<id>/build_meta.json` 记录产物哈希）。

### 3.2 `assets/manifest.json` 规范
```json
{
  "schema_version": "1.0",
  "assets": {
    "stanford_armadillo": {
      "kind": "external_surface",
      "source_url": "https://graphics.stanford.edu/pub/3Dscanrep/armadillo/Armadillo.ply.gz",
      "license": "Stanford 3D Scanning Repository (academic/research use)",
      "raw_file": "raw/stanford_armadillo/Armadillo.ply",
      "raw_sha256": "<verified-sha256-after-first-fetch>",
      "normalize": {
        "rotate_euler_deg": [0.0, 180.0, 0.0],
        "target_axis": "height_y",
        "target_extent_m": 0.020,
        "anchor": "bottom_center_origin"
      },
      "variants": {
        "coarse": { "remesh_edge_m": 0.0014, "tet_method": "gmsh", "tet_max_edge_m": 0.0016, "element": "p1" },
        "standard": { "remesh_edge_m": 0.0010, "tet_method": "gmsh", "tet_max_edge_m": 0.0011, "element": "p2p0" },
        "fine": { "remesh_edge_m": 0.0007, "tet_method": "gmsh", "tet_max_edge_m": 0.0008, "element": "p2p0" }
      },
      "surface_regions": {
        "default": 0,
        "feet_clamp": { "rule": "y_le_fraction", "fraction": 0.06 }
      }
    },
    "stanford_bunny": {
      "kind": "external_surface",
      "source_url": "https://graphics.stanford.edu/pub/3Dscanrep/bunny.tar.gz",
      "license": "Stanford 3D Scanning Repository (academic/research use)",
      "raw_file": "raw/stanford_bunny/bun_zipper.ply",
      "raw_sha256": "<verified-sha256-after-first-fetch>",
      "normalize": {
        "rotate_euler_deg": [0.0, 0.0, 0.0],
        "target_axis": "height_y",
        "target_extent_m": 0.018,
        "anchor": "bottom_center_origin"
      },
      "variants": {
        "base": { "remesh_edge_m": 0.0011, "tet_method": "gmsh", "tet_max_edge_m": 0.0012, "element": "p2p0" },
        "standard": { "remesh_edge_m": 0.0008, "tet_method": "gmsh", "tet_max_edge_m": 0.0009, "element": "p2p0" }
      },
      "surface_regions": {
        "default": 0,
        "ears": { "rule": "y_ge_fraction", "fraction": 0.62 },
        "base_clamp": { "rule": "y_le_fraction", "fraction": 0.08 }
      }
    }
  }
}
```

### 3.3 几何预处理与网格质量门禁
当前已落地的预处理管线依赖 `trimesh` + `pymeshfix` + `pymeshlab` + `fast-simplification` + `tetgen` + `scipy`（隔离进程执行，实测参数与字段见 [05_phase1_workflow.md](05_phase1_workflow.md)），**任何一步不通过则直接拒绝产出并打印诊断**：
1. **读入与修复**：支持 `.ply` / `.obj` / `.stl` / `.off` / `.msh`；检查封闭水密（watertight）、非流形边、零面积退化面、法向统一朝外（Stanford Bunny 原始 `bun_zipper.ply` 底部有孔，先封闭补洞再体网格化）。
2. **SI 归一化**：旋转对齐为 `Y-up`（与 `sphandipc` 默认重力 `gravity = -9.81` 沿 `-Y` 一致），缩放到目标物理米制尺寸，按 `anchor` 平移到规范原点。
3. **均匀重网格与 P1 四面体化**：先用 `pymeshlab`（可选等值面重采样 + 各向同性重网格）与 `pymeshfix` 清理薄壁接触，再由 `tetgen` 生成质量约束 P1 四面体网格。
4. **网格质量硬门禁**（直接对应 `sphandipc` 接触与 FEM 数值要求）：
   - 所有四面体体积严格为正（$\det > 0$，最小体积 $> 10^{-15}\text{ m}^3$）；
   - 统计并检查最小碰撞三角面高 $h_{\min}$ 与最短边长 $e_{\min}$（决定 `solid_contact_model=material` 下的有效 `solid_dhat_m`），若 $h_{\min}$ 过小（存在银针三角形 sliver）自动触发重网格优化或报错；
   - 若指定 `element == "p2p0"`，复用与 `sphandipc/benchmarks/quadratic_geometry.py` 数学完全一致的 10 节点宏元升阶规则（顶点 0–3 + 六条边中点 4–9，每宏元对应 8 个正向线性碰撞子四面体）。
5. **通用流体初始化工具箱（`src/sphbench/assets/fluid_sampler.py`）**：
   - `sample_box` / `sample_sphere` / `sample_cylinder` / `sample_bridge`（精确积分质量校准，保持不同分辨率液量一致）；
   - `sample_in_mesh_sdf(mesh, dx, clearance)`：在任意封闭网格内部按格点采样粒子并裁剪距壁面 $< \text{clearance}$ 的粒子；
   - `sample_bath_avoiding_solids(bounds, solid_meshes, dx, clearance)`：在容器液池中精确扣除任意复杂 3D 软体/刚体及其安全间隙（通常 $\ge 0.55\,\Delta x$ 或 $\ge \text{fluid\_solid\_dhat}$），彻底避免初态穿透或极大初始 IPC 屏障力；
   - `sample_surface_film(mesh, face_mask, thickness, dx, clearance)`：沿指定表面区域外法向偏移生成多层等厚液膜（用于湿润软球、精修青蛙舌尖液膜、兔耳贴膜）。

---

## 4. 基准中间表示（Benchmark IR v2）规范

**核心设计原则**：`Benchmark IR v2` 是算例定义层与所有求解器适配器之间的唯一合同。它直接向后兼容 `sphandipc` 的原生粒子优先二进制数组，同时以结构化 JSON 描述完整物理语义，使外部基线无需猜测任何隐含约定。

### 4.1 导出算例目录结构（`case_bundle/`）
```text
case_bundle/
├── case.json               # Benchmark IR v2 完整元信息、材料、阶段、驱动、发射器、探针、相机与哈希
├── input/                  # 标准化 SI 制小端二进制数组（粒子优先 [0, nf)，固体在 [nf, n)）
│   ├── x_ref.bin           # float64 (n, 3) 参考/静息坐标 (m)
│   ├── x_initial.bin       # float64 (n, 3) 初始坐标 (m)
│   ├── v_initial.bin       # float64 (n, 3) 初始速度 (m/s)
│   ├── mass.bin            # float64 (n,)   节点质量 (kg)
│   ├── fixed.bin           # uint8   (n,)   固定掩码 (0/1)
│   ├── body_id.bin         # int64   (n,)   实体分组 ID
│   ├── surface.bin         # int64   (ns, 3) 碰撞外表面三角形（零基）
│   ├── surface_material.bin# int64   (ns,)  逐面涂层 ID（对应 equilibrium_angles 索引）
│   ├── tets.bin            # int64   (nt, 4) 线性/碰撞四面体（零基）
│   ├── tet10.bin           # int64   (nm, 10) 可选：P2/P0 宏单元（nt == 8*nm）
│   ├── tet_young.bin       # float64 (nt,)  杨氏模量 (Pa)
│   ├── tet_poisson.bin     # float64 (nt,)  泊松比
│   ├── tet_density.bin     # float64 (nt,)  固体密度 (kg/m^3)
│   └── active_initial.bin  # uint8   (nf,)  可选：初始激活掩码（有 Emitter 预分配池时存在）
└── geometry_export/        # 可选轻量人类/外部基线可读副本（供直接吃 OBJ/MSH/PLY 的基线按需读取）
    ├── bodies/<body_name>.obj
    └── bodies/<body_name>.msh
```

### 4.2 `case.json` 核心字段（Schema v2.0）
```json
{
  "ir_version": "2.0",
  "case_id": "armadillo_water_jet",
  "arm_id": "hydrophilic",
  "resolution": "standard",
  "solid_resolution": "standard",
  "units": "SI",
  "control_group": {
    "baseline_arm": "hydrophilic",
    "varied_fields": ["coatings.armadillo.equilibrium_deg"],
    "expected_invariants": ["solids_sha256", "initial_liquid_sha256", "emitters", "stages", "camera"]
  },
  "counts": {
    "nodes": 48500,
    "liquid_slots": 40000,
    "initial_active_liquid": 0,
    "fem_tetrahedra": 2100,
    "collision_tetrahedra": 16800,
    "surface_triangles": 5600
  },
  "groups": [
    { "id": 0, "name": "water_jet", "kind": "fluid", "start": 0, "count": 40000 },
    { "id": 1, "name": "armadillo", "kind": "tet", "element": "p2p0", "start": 40000, "count": 8400, "coating_id": 1 },
    { "id": 2, "name": "nozzle", "kind": "wall", "start": 48400, "count": 100, "coating_id": 0 }
  ],
  "physics": {
    "diameter": 0.0004,
    "rho0": 1000.0,
    "nu": 1e-6,
    "bulk_modulus": 200000.0,
    "repulsion_modulus": 50000.0,
    "incremental_bulk_modulus": 0.0,
    "surface_tension": 0.072,
    "surface_support_ratio": 3.0,
    "surface_smoothing": 0.05,
    "surface_area_scale": 4.67,
    "equilibrium_angles": [90.0, 35.0, 125.0],
    "wetting_reference_area": false,
    "joint_solid": "p2p0",
    "p2_quadrature_theta": 0.25,
    "p2_orientation_activation": 0.05,
    "solid_contact_model": "material",
    "dhat": 0.00016,
    "kappa": 1e7,
    "fluid_solid_pressure": 2560.0,
    "fluid_solid_activation": "wall_peak",
    "friction": 0.1,
    "friction_epsv": 0.01,
    "gravity": -9.81,
    "dt": 0.0001,
    "newton_tol": 1e-4,
    "max_newton": 80,
    "ccd_tol": 1e-9
  },
  "stages": [
    {
      "name": "jet_impact",
      "duration_s": 0.060,
      "dt_s": 0.0001,
      "prescribed_supports": [],
      "applied_loads": []
    }
  ],
  "emitters": [
    {
      "id": "main_nozzle",
      "shape": "disk",
      "origin_m": [-0.018, 0.012, 0.0],
      "normal": [1.0, 0.0, 0.0],
      "radius_m": 0.0018,
      "velocity_m_s": [2.2, 0.0, 0.0],
      "t_start_s": 0.0,
      "t_end_s": 0.045,
      "spacing_m": 0.0004,
      "clearance_m": 0.00022,
      "recycle": false
    }
  ],
  "outflows": [
    {
      "id": "domain_box",
      "kind": "outside_aabb",
      "min_m": [-0.04, -0.02, -0.04],
      "max_m": [0.06, 0.05, 0.04]
    }
  ],
  "probes": {
    "metric_plugins": ["wet_contact_coverage", "solid_deformation", "contact_audit"],
    "params": { "target_body": "armadillo" }
  },
  "visualization": {
    "views": [
      { "name": "side", "projection": "xy", "bounds_m": [[-0.025, 0.035], [-0.002, 0.028]] },
      { "name": "top",  "projection": "xz", "bounds_m": [[-0.025, 0.035], [-0.020, 0.020]] },
      { "name": "iso",  "projection": "iso", "elev_deg": 22.0, "azim_deg": -55.0 }
    ],
    "keyframe_times_s": [0.0, 0.010, 0.020, 0.035, 0.050, 0.060],
    "preview_fps": 24,
    "body_colors": { "water_jet": "#2b8cbe", "armadillo": "#d95f02", "nozzle": "#636363" }
  },
  "hashes": {
    "input_sha256": {},
    "solids_sha256": "...",
    "initial_liquid_sha256": "..."
  }
}
```

### 4.3 自动单变量受控检验（Control Verifier）
在运行任何 `suite`（消融或跨求解器对照）前，框架必须自动执行 `verify_suite_controls()`：
1. 校验同一对照组的各 `arm` 除声明的 `varied_fields` 外，`solids_sha256`、`initial_liquid_sha256`、`stages`、`emitters`、`visualization.views` 必须严格相等（允许 `dry` 臂无液体、`rigid` 臂将目标软体替换为同外表面的 `wall` 并在 `varied_fields` 显式声明）。
2. 对每个导出的 `case_bundle` 自动运行前向体检（当 `sphipc_next` 可用时调用 `--contact-health`，检查初始粒子/固体间隙、静息固固屏障力、最小四面体体积与质量一致性），若静息穿透或初始屏障力异常则直接阻断长跑并报警。

---

## 5. 统一运行目录与两级留存规格

### 5.1 规范目录结构
所有运行产出统一落在 `runs/`（可通过 `--runs-root` 指向大盘路径）：
```text
runs/
└── <suite_id>/<batch_id>/
    ├── suite_manifest.json              # 整套实验配置、控制校验结果、git commit 与机器信息
    ├── compare/                         # 跨 arm / 跨 solver 自动汇总产物
    │   ├── comparison_table.csv
    │   ├── comparison_table.md
    │   ├── comparison_curves.png
    │   ├── comparison_keyframes.png     # 同物理时刻并排关键帧拼图
    │   └── comparison_side_by_side.mp4  # 同物理时钟并排示意图视频
    └── <case_id>/
        └── <arm_id>/
            └── <solver_id>/             # 例：sphipc_cuda / sphipc_cpu / cps_xie23 / sticky_ipc / akinci13
                └── <resolution>/        # 例：base / standard / fine
                    └── <run_id>/        # 例：20261202_143012_a1b2c3d
                        ├── case_bundle/             # 本次运行的完整不可变输入 IR（含 hashes）
                        ├── run_meta.json            # 求解器版本/commit、命令行、GPU/CPU 型号、起止时间、状态
                        ├── capabilities.json        # 求解器能力声明（决定哪些指标为真实值 vs N/A）
                        ├── native_raw/              # 【级 1：完整原生全程】求解器原始阶段输出、checkpoints、日志、wall_loads、accepted_x.f64
                        ├── standard_trajectory/     # index.json 和各字段 NPY，供测量/示意图/Review 序列消费
                        ├── audit.json               # 独立几何审计（CCD 穿透 / 四面体翻转 / 质量守恒 / 残差）
                        ├── cost.json                # 墙钟、分阶段耗时、步数、拒步数、峰值 VRAM/RAM
                        ├── metrics.csv              # 逐帧定量曲线（含通用列 + 算例插件列）
                        ├── summary.json             # 单次运行核心标量汇总（自动汇总入 comparison_table）
                        ├── preview/                 # 【自动产出：快速直观示意图】
                        │   ├── keyframes_sheet.png  # 多视角关键帧拼图（粒子 + 弹性体 + 物理时间标注）
                        │   ├── curves.png           # 关键物理量随时间曲线
                        │   └── preview.mp4          # 轻量多视角轨迹动画
                        └── review_seq/              # 【一键导出：图形学社区标准 Review 序列】
                            ├── fluid_0000.ply ...   # 仅含当前激活粒子，附属性 vx,vy,vz,speed,rho,component_id
                            ├── solid_0000.obj ...   # 软体/刚体表面三角网（按 group 分材质或附属性）
                            ├── solid_tet_0000.vtu ... # 可选：体网格（带单元 det_F 与 stress/strain 标量，供 ParaView 切剖面查翻转）
                            └── sequence_manifest.json # 帧号到物理时刻 t_s 映射表，供 ParaView / Blender / Houdini 读取
```

### 5.2 跨求解器通用标准轨迹

各适配器将标准轨迹写入 `standard_trajectory/`。索引为 `index.json`，数组按字段保存成独立的小端 NPY 文件，可顺序写入并按帧内存映射读取。
- `t_s`: `float64 (F,)` — 物理时刻（秒，严格递增，帧 0 为 `t=0`）
- `x` 为 `float64 (F, n, 3)` 全部节点坐标，`outer` 和 `stage` 登记各接受段是否为外层端点及其阶段。
- `active_fluid`: `uint8 (F, nf)` — 可选（有 Emitter/Outflow 时必存），标记每帧哪些流体粒子处于激活态
- `tri`、`tet`、`body_id`、`surface_material` 是独立的静态 int64 数组。`nf` 和 `dx_m` 位于 JSON 索引中。
- `v` 和 `rho` 是可选逐帧场。壁面及支承力逐段保存在原生轨迹中。

> 默认完整保留 `native_raw/`（含 `accepted_x.f64`、`wall_loads.f64`、`checkpoints/`、`residuals.csv`、`joint_timing.csv`）和 `standard_trajectory/`。每次运行和每套矩阵都分配独立目录。

---

## 6. 指标、审计与双轨可视化规格

### 6.1 通用必出指标（所有算例 × 所有求解器）
| 类别 | 指标字段 | 口径与缺失规则 |
|---|---|---|
| 完成度 | `completed_ratio`, `final_time_s`, `target_time_s`, `status` (`completed`/`partial`/`failed`) | 严禁静默截断；未跑满必须标注首个失败时刻与原因 |
| 几何安全 | `fluid_solid_ccd_hits`, `solid_solid_ccd_hits`, `tet_inversion_failures`, `min_endpoint_det_F`, `min_segment_det_F` | `sphipc` 由原生 `--audit-material-geometry` 独立复核；外部基线若能提供完整轨迹，由 `sphbench` 调用独立的 `sphipc_benchmark_cpu --audit-material-geometry` 或等价 Python 端点几何检查做统一口径复查，无法计算的项显式标 `null` 并注明 `N/A` |
| 守恒与稳定性 | `active_liquid_mass_drift_rel`, `max_speed_m_s`, `max_true_linear_residual`, `bisection_rejections` | 无液体基线（如 Sticky IPC）流体相关项显式标 `N/A` |
| 计算成本 | `wall_time_s`, `ms_per_outer_frame`, `peak_vram_mib`, `peak_ram_mib`, `hardware_profile` | 同机单卡实测，记录显卡型号与运行模式（独占/共享） |

### 6.2 双轨可视化规格
1. **Track 1（自动快速示意图 — 每次运行结束自动生成）**：
   - **目标**：不追求照片级渲染、零 Blender 依赖，确保**绝对清晰地看见“流体粒子在哪里、软体如何变形与接触、液桥/液冠/折纸/兔耳是否成立”**。
   - **实现**：基于 `matplotlib`（+ `imageio-ffmpeg`，与 `sphandipc/.tools/bench-env` 现有依赖完全兼容，无需额外重型 GUI 依赖）：
     - 同一画布按算例 `visualization.views` 排布 2–3 个固定视角（如正交侧视 + 俯视 + 3D 斜视）；
     - 弹性体用深度排序的半透明着色三角面片 + 清晰轮廓边绘制（不同实体/涂层不同色）；
     - 激活流体粒子用按景深排序的散点绘制（可选按速度或连通分量/湿润归属着色），直观展示液滴、射流、细丝、残液；
     - 画布顶部固定显示：`case / arm / solver / resolution`、物理时间 `t (ms)`、当前激活粒子数、核心状态（如最小 `det F`、穿模数）。
   - **产物**：`preview/keyframes_sheet.png`（6–8 个预设关键时刻拼图）、`preview/preview.mp4`、`preview/curves.png`。
   - **跨组并排对比**：`bench compare <suite_dir>` 自动按**同一物理时刻、同一坐标范围、同一比例尺**将同算例的不同消融臂或不同基线拼成 `comparison_keyframes.png` 与 `comparison_side_by_side.mp4`。

2. **Track 2（图形学社区标准 Review 序列 — 支持跑完自动或一键 `bench export-review`）**：
   - 每外层帧（或按 `--stride` 抽帧）导出：
     - `fluid_XXXX.ply`（binary little-endian PLY，包含 `x, y, z, vx, vy, vz, speed, rho, particle_id`）；
     - `solid_XXXX.obj`（按 `body_name` 与 `coating_id` 分 `g` / `usemtl`，包含完整变形后外表面）；
     - `solid_tet_XXXX.vtu`（可选 `--with-tets`，含逐单元 `det_F`，拖进 ParaView 做 Clip 切面可直接审查内部四面体有无畸变与翻转）。
   - 同步输出 `sequence_manifest.json` 和最小 ParaView/Blender 导入模板说明，后续论文出图时直接对接 Blender Cycles / Houdini。

---

## 7. CLI 接口规划（`bench`）

安装后统一提供 `python -m sphbench`（及入口脚本 `bench`）：
- `bench assets list|fetch|prepare|verify [asset_id]`：管理外部 3D 资产与预处理缓存。
- `bench case list|inspect|build <case_id> [--arm ...] [--resolution ...] [--out ...]`：构建并校验单个 Benchmark IR v2 算例包（含 `--contact-health` 体检）。
- `bench run <case_id> --arm <arm> --solver <solver_id> --resolution <res> [--no-preview] [--export-review]`：端到端执行“构包 → 求解 → 审计 → 指标 → 示意图 → 可选 Review 序列”。
- `bench suite verify|run <suite_id|suite.json> [--solvers ...]` 执行受控校验。`run` 随后调度实验并生成 `compare/` 汇总。
- `bench measure <run_dir>` / `bench preview <run_dir>` / `bench export-review <run_dir>` / `bench compare <suite_run_dir>`：所有后处理命令均可独立重复执行（只读消费 `standard_trajectory` 与 `native_raw`）。
- `bench solvers list|check`：列出所有已注册求解器适配器、可执行文件路径可用性与能力矩阵。
