# 系统架构与 Benchmark IR v2 规范

> **配套文档**：[运行与扩展手册](workflow.md) · [算例总目录与基线契约](benchmarks.md) · [原生粒子发射与流出接口](emitter_outflow_spec.md)

---

## 1. 设计目标

`sphandipc_bench` 将**算例构造、受控变量校验、求解器调用、独立几何审计、物理测量与可视化导出**解耦为一套独立于特定求解器的基准平台：

1. **独立仓库、外部调用**：通过 CLI 与二进制数组接口调用 `sphandipc` 原生求解器及任意外部基线插件，不侵入求解器源码。
2. **严格受控的单变量对比**：内置基于 SHA-256 的输入指纹与叶路径 diff 校验（`bench suite verify`），确保消融组与跨求解器对比中，除声明更改的字段外，其余几何、初始粒子、涂层、驱动与时钟完全一致。
3. **求解器无关的 Benchmark IR v2**：所有算例编译为 SI 制标准算例包（`case.json` + `input/*.bin`），内置适配器与外部基线共享同一输入合同。
4. **完整留存 + 双轨可视化**：保留原生运行产物（`native_raw/`）并导出统一标准轨迹（`standard_trajectory/`）；自动生成多视角快速预览图板/视频（`preview/`），并支持一键导出供 Blender / Houdini / ParaView 使用的几何序列（`review_seq/`）。
5. **跨机友好**：Git 仅跟踪轻量化清单、代码、测试与报告图板；原始网格、处理缓存与完整轨迹按 `.gitignore` 留在本地，并可通过 `local_paths.json` 或 `SPHBENCH_*` 环境变量灵活挂载大盘。

---

## 2. 六层系统架构

```mermaid
flowchart TD
    A["1. Asset & Geometry Layer<br/>assets/manifest.json + TetGen 预处理 / 程序化四面体<br/>(水密修复 / 归一化 / P1-P2 升阶 / 涂层分区 / SDF 流体采样)"] --> B
    B["2. Case & Suite Layer<br/>cases/ (SI 算例构造器) + suites/ (受控对比矩阵)<br/>单变量 diff 校验 + SHA-256 域指纹"] --> C
    C["3. Benchmark IR v2<br/>标准 SI 算例包: case.json + input/*.bin"] --> D1
    C --> D2
    D1["4a. Native Adapters<br/>sphipc_cpu / sphipc_cuda"] --> E
    D2["4b. External Baseline Plugins<br/>sphbench.adapters entry points (如 jeske23 / akinci13)"] --> E
    E["5. Unified Run Store<br/>runs/.../run_id/<br/>native_raw/ + standard_trajectory/ + audit/cost/summary"] --> F1
    E --> F2
    E --> F3
    F1["6a. Metrics & Independent Audit<br/>通用指标 + 算例探针插件 + 跨臂汇总"]
    F2["6b. Fast Schematic Preview<br/>多视角关键帧 PNG + 对比视频 MP4 + 曲线"]
    F3["6c. Review Sequence Export<br/>PLY 粒子 + 分材质 OBJ + 含 det_F 的 VTU"]
```

---

## 3. 资产层与网格质量门禁

### 3.1 外部资产注册表（`assets/manifest.json`）

- **Git 跟踪**：`assets/manifest.json` 与 `src/sphbench/assets/` 预处理代码；Group 4 程序化生成的轻量 `.npz` 网格随 `cases/g4_hero_wet_ipc/` 跟踪以便开箱即用。
- **Git 忽略**：`assets/raw/`、`assets/processed/`、`assets/cache/`，可通过 `SPHBENCH_ASSETS_ROOT` 或 `local_paths.json` 指向共享目录。
- 当前 `assets/manifest.json` 采用 `version: 1` 格式（`stanford_armadillo`、`stanford_bunny`）：

```json
{
  "version": 1,
  "assets": {
    "stanford_armadillo": {
      "source": "Stanford 3D Scanning Repository",
      "url": "https://graphics.stanford.edu/pub/3Dscanrep/armadillo/Armadillo.ply.gz",
      "archive_sha256": "...",
      "file": "Armadillo.ply",
      "sha256": "...",
      "normalize": { "rotate_xyz_deg": [0, 180, 0], "height_m": 0.020, "anchor": "bottom_center" },
      "variants": {
        "base": { "surface_faces": 1100, "max_volume_m3": 2e-10, "radius_edge_ratio": 1.6, "min_altitude_m": 1e-6, "element": "p1" },
        "standard": { "surface_faces": 2200, "surface_voxel_m": 0.00040, "max_volume_m3": 8e-11, "radius_edge_ratio": 1.5, "min_altitude_m": 1e-6, "element": "p2p0" }
      }
    }
  }
}
```

### 3.2 预处理与质量检查

`bench assets prepare <id> --variant base|standard` 在隔离进程中执行 `trimesh` + `fast-simplification` + `pymeshfix` + `pymeshlab` + `tetgen` 管线，并将工具版本与产物哈希写入 `build_meta.json`：

1. **修复与规范化**：去重去退化面、补洞、可选体素等值面重采样、各向同性重网格、法向朝外校验，按 `Y-up`（重力 `-Y`）缩放至目标米制高度并将底面中心对齐原点。
2. **四面体化与升阶**：TetGen 生成质量约束 P1 单元；`p2p0` 变体共享六条边中点升阶为 10 节点宏元（顶点 `0..3` + 边中点 `01,02,03,12,13,23`），每宏元拆分 8 个正向碰撞子四面体。
3. **质量门禁**（`src/sphbench/assets/geometry.py:quality`）：四面体体积严格为正（默认 `> 1e-15 m³`）、表面最小三角形高大于变体下限、四面体 mean ratio 默认不低于 `0.04`。

### 3.3 流体采样工具箱（`src/sphbench/assets/fluid_sampler.py`）

支持规则解析体积采样（`box`、`sphere`、`spheres`、`hemisphere`、`cylinder`、`spherical_shell`、`bridge`）以及基于有符号距离场的避障采样（`in_mesh`、`bath`（支持 `mesh_units=true` 应对微米级小面）、`film`）。所有采样器返回 `Samples(x, volume_m3)` 并按体积守恒均分单粒子质量。

---

## 4. Benchmark IR v2 规范

### 4.1 算例包目录（`case_bundle/`）

```text
case_bundle/
├── case.json               # 完整 SI 元信息、材料、阶段、发射/流出、探针、可视化与数组 SHA-256
├── preflight.json          # 可选：初态流固净空与原生 --contact-health 体检结果
└── input/                  # C 行主序、小端、零基全局索引（流体槽位 [0, nf) 在前，固体 [nf, n) 在后）
    ├── x_ref.bin           # float64 (n, 3)   参考/静息坐标 (m)
    ├── x_initial.bin       # float64 (n, 3)   初始坐标 (m)
    ├── v_initial.bin       # float64 (n, 3)   初始速度 (m/s)
    ├── mass.bin            # float64 (n,)     节点质量 (kg)
    ├── fixed.bin           # uint8   (n,)     固定掩码 (0/1)
    ├── body_id.bin         # int64   (n,)     实体分组 ID
    ├── surface.bin         # int64   (ns, 3)  碰撞外表面三角形
    ├── surface_material.bin# int64   (ns,)    逐面涂层编号（索引 physics.equilibrium_angles）
    ├── tets.bin            # int64   (nt, 4)  碰撞四面体
    ├── tet10.bin           # int64   (nm, 10) 可选：仅 joint_solid="p2p0" 且 nt > 0 时存在（nt = 8*nm）
    ├── tet_young.bin       # float64 (nt,)    杨氏模量 (Pa)
    ├── tet_poisson.bin     # float64 (nt,)    泊松比
    ├── tet_density.bin     # float64 (nt,)    固体密度 (kg/m³)
    └── active_initial.bin  # uint8   (nf,)    可选：含储备槽位或发射/流出时存在
```

### 4.2 `case.json` 核心结构（与 `src/sphbench/ir.py` 一致）

```json
{
  "ir_version": "2.0",
  "units": "SI",
  "case_id": "example_case",
  "arm_id": "baseline",
  "resolution": "base",
  "counts": {
    "nodes": 12000,
    "liquid_slots": 8000,
    "initial_active_liquid": 8000,
    "fem_tetrahedra": 1200,
    "collision_tetrahedra": 1200,
    "surface_triangles": 900
  },
  "groups": [
    { "id": 0, "name": "water", "kind": "fluid", "start": 0, "count": 8000 },
    { "id": 1, "name": "body", "kind": "tet", "element": "p1", "start": 8000, "count": 3900 },
    { "id": 2, "name": "tank", "kind": "wall", "start": 11900, "count": 100 }
  ],
  "physics": {
    "solver": "joint",
    "joint_solid": "p1",
    "diameter": 0.0005,
    "dhat": 0.00015,
    "rho0": 1000.0,
    "nu": 1e-6,
    "bulk_modulus": 200000.0,
    "repulsion_modulus": 50000.0,
    "surface_tension": 0.072,
    "equilibrium_angles": [90.0, 30.0],
    "solid_contact_model": "material",
    "fluid_solid_pressure": 2560.0,
    "fluid_solid_activation": "wall_peak",
    "gravity": -9.81
  },
  "stages": [
    { "name": "advance", "duration_s": 0.05, "dt_s": 0.00025, "prescribed_supports": [], "applied_loads": [] }
  ],
  "emitters": [],
  "outflows": [],
  "probes": { "probe_name": {} },
  "visualization": {
    "bounds_m": [[-0.01, 0.0, -0.01], [0.01, 0.02, 0.01]],
    "views": ["xy", "iso", "slice_xy"],
    "preview_fps": 24,
    "playback_s": 5.0,
    "keyframe_times_s": [0.0, 0.01, 0.02, 0.03, 0.04, 0.05]
  },
  "input": { "x_ref": { "dtype": "<f8", "shape": [12000, 3], "sha256": "..." } },
  "hashes": { "solids_sha256": "...", "initial_liquid_sha256": "..." }
}
```

### 4.3 单变量受控校验（`verify_controls`）

套件运行前自动对所有臂构包并逐叶路径比对 `case.json` 与二进制哈希：
- 仅允许 `varied_fields` 中显式列出的叶路径或具名数组发生变化；
- 按 `expected_invariants` 锁定 `solids_sha256` 与/或 `initial_liquid_sha256`；
- 原生适配器在推进前执行流固最小净空复查与求解器 `--contact-health`，静息屏障力或初态净空不达标即中止并保留 `preflight.json`。

---

## 5. 统一运行目录与标准轨迹

每次独立运行或套件批次写入 `runs/`（可用 `--runs-root` 重定向）：

```text
runs/<suite_id>/<batch_id>/
├── suite_manifest.json              # 套件校验结果、控制 diff、框架与求解器版本指纹
├── compare/                         # 跨臂/跨求解器汇总：CSV、MD、曲线、并排关键帧与 MP4
└── <case_id>/<arm_id>/<solver_id>/<resolution>/<run_id>/
    ├── case_bundle/                 # 本次运行的不可变输入 IR
    ├── run_meta.json                # 求解器版本/commit、硬件信息、状态与起止时间
    ├── capabilities.json            # 求解器能力声明
    ├── native_raw/                  # 完整原生阶段输出、日志、检查点与追踪流
    ├── standard_trajectory/         # index.json + 分字段 NPY（支持 numpy mmap 按帧读取）
    ├── audit.json                   # 独立几何审计（两类 CCD、连续翻转与质量守恒）
    ├── cost.json                    # 墙钟、接受段、拒步、峰值 VRAM/RAM 与最大真残差
    ├── metrics.csv                  # 逐接受帧通用与探针指标
    ├── summary.json                 # 单次运行核心标量汇总
    ├── preview/                     # 自动生成的 keyframes_sheet.png、curves.png、preview.mp4
    └── review_seq/                  # 可选：fluid_*.ply、solid_*.obj + coatings.mtl、solid_tet_*.vtu、sequence_manifest.json
```

`standard_trajectory/` 的核心 NPY 字段：
- 逐帧：`t_s (F,)`、`stage (F,)`、`outer (F,)`、`x (F, n, 3)`，以及可选 `v (F, n, 3)`、`rho (F, nf)`、`active_fluid (F, nf)`、`born_fluid (F, nf)`、`wall_force_N (F, ng, 3)`；
- 静态：`x_ref`、`mass`、`fixed`、`body_id`、`tri`、`surface_material`、`tet`、可选 `tet10`。

---

## 6. 命令行工具概览（`bench`）

- `bench assets list|fetch|prepare|verify [asset_id] [--variant base|standard]`
- `bench case list|inspect|build|verify <case_id|bundle_dir> [--arm ...] [--resolution ...] [--window-s ...]`
- `bench solvers list|check [solver_id]`
- `bench run <case_id|bundle_dir> [--arm ...] [--resolution ...] [--solver ...] [--window-s ...] [--export-review] [--with-tets]`
- `bench suite verify|run <suite_id|suite.json> [--solvers ...] [--arms ...] [--resolution ...] [--window-s ...]`
- `bench measure|audit|preview|export-review|compare <dir> [...]`
