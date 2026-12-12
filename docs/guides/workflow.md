# 基准运行与扩展手册

## 安装与路径配置

使用 Python 3.12 的虚拟环境，在项目根执行 `python -m pip install -e ".[assets,test]"`。只做求解与后处理时可以安装 `python -m pip install -e .`。`bench` 与 `python -m sphbench` 使用同一个入口。Linux 的 PyMeshLab 二进制包使用系统 OpenGL 库，渲染示意图使用无窗口的 Agg 后端。

| 环境变量 | 默认位置或用途 |
| --- | --- |
| `SPHBENCH_ROOT` | 本项目根目录，包含 `cases/`、`suites/`、`assets/manifest.json` |
| `SPHBENCH_ASSETS_ROOT` | `<root>/assets`，保存 `raw/` 和 `processed/` |
| `SPHBENCH_RUNS_ROOT` | `<root>/runs`，也可逐次传 `--runs-root` |
| `SPHBENCH_SOLVER_ROOT` | `<root>/../sphandipc` |
| `SPHBENCH_SPHIPC_CPU` | 主仓 `build/sphipc_benchmark_cpu[.exe]` |
| `SPHBENCH_SPHIPC_CUDA` | 主仓 `build/sphipc_next[.exe]`，显式传 `--backend cuda` |
| `SPHBENCH_SPLISHSPLASH_PYTHON` | 选装 SPlisHSPlasH 基线插件使用的解释器，默认当前 Python。可指向仓外独立环境。[安装、实跑和参数映射](../reports/baseline_jeske23_setup.md) |
| `SPHBENCH_STICKY_PYTHON` | [Sticky IPC 法向黏附子集](../reports/baseline_sticky_ipc.md) 使用含 IPC Toolkit 的独立 Python。 |
| `SPHBENCH_PERIDYNO_BIN` / `SPHBENCH_PERIDYNO_PROFILE` | [PeriDyno 自由面 CUDA 驱动及原生参数文件](../reports/baseline_peridyno_liu26.md)。IR 显式提供参数时优先使用 IR。 |
| `SPHBENCH_CPS_BIN` / `SPHBENCH_CPS_REPO` | [CPS 独立构建](../reports/baseline_cps_xie23.md) 的程序和源码目录。默认使用 `../baselines/cps-xie23/build/sphipc_next_host[.exe]`，另需当前 CPU 程序独立复核几何。 |
| `SPHBENCH_QIAO_BIN` | [Qiao 静滴](../reports/baseline_qiao26.md)的 FP64 CUDA 程序，默认 `../baselines/qiao26/qiao[.exe]`。当前 CPU 程序独立回放每个显式校正端点。 |
| `SPHBENCH_PROBST_BIN` / `SPHBENCH_PROBST_THREADS` / `SPHBENCH_PROBST_SUBSTEPS` | [Probst 单相压力与张力](../reports/baseline_probst24.md)的 CPU 程序、线程数与每外帧子步数。 |

也可在项目根创建本机的 `local_paths.json`。键名取上述变量去掉 `SPHBENCH_` 后的小写形式。环境变量优先，配置里的相对路径以项目根为基准。示例适用于使用大盘挂载点的 Linux 主机。

```json
{
  "assets_root": "/data/sphbench/assets",
  "runs_root": "/data/sphbench/runs",
  "solver_root": "../sphandipc"
}
```

Windows 可在 PowerShell 设置 `$env:SPHBENCH_RUNS_ROOT = 'D:\SPH\runs'`。在 lab-gpu 上设置该端的实际路径后执行 `bench solvers check sphipc_cuda`，版本报告会列出后端、设备、求解器提交和二进制 SHA-256。两端可以直接复制同一套 `raw/`、`processed/` 缓存，并用 `assets verify` 复核产物哈希。

## 资产与流体

`assets/manifest.json` 固定了下载包及解包后网格的 SHA-256。`bench assets fetch <id>` 只提取登记的成员。也可以把原始网格放进 `raw/<id>/<file>`。`bench assets prepare <id> --variant base|standard` 在隔离的进程中处理表面，成功后发布缓存。`build_meta.json` 记录工具版本、输入和产物哈希、网格化参数和质量统计。比较运行使用完全相同的已验证缓存，跨机复建时可用产物哈希核对。

预处理接受 PLY、OBJ、STL、OFF 和含三角表面的 MSH。管线执行减面、补洞、各向同性重网格、外法向检查、旋转和米制归一化。外壳底面中心落在原点，Y 轴向上。`standard` 扫描模型另做登记格距的零等值面重采样，细于该格距的表面特征可能被平滑。TetGen 生成质量约束 P1 单元；所有档位均输出四节点直边单元。

质量报告包括最小和最大体积、总体积、最短表面边、最小表面三角形高、四面体 mean ratio 的最小值及 5% 分位数。体网格都要求单元体积大于 `1e-15 m³`，表面高大于变体登记的下限。mean ratio 在正四面体上为 1，默认下限为 0.04。`max_volume_m3` 是传给体网格器的目标值，报告中的最大体积是实测值。

`sphbench.assets.fluid_sampler` 的函数返回 `Samples(x, volume_m3)`。`particle_mass(rho)` 把液量均分到粒子。盒、球、Y 轴圆柱和抛物线半径液桥使用解析体积。网格填充与避障液池采用保留的格点数乘以 `dx³`。液膜按选面面积和厚度计量，按指定面外法向分层，并按全表面带符号距离裁剪。网格查询按批进行。只用于定义液体形状的封闭几何可写在 `sampling_surfaces` 中。

## 新增算例和对照

复制 [smoke_drop.json](../../cases/smoke_drop.json) 到 `cases/<case_id>.json`。位置、间隙和粒径用 m，速度用 m/s，重力用 m/s²，密度用 kg/m³，应力用 Pa，时间用 s。每个阶段的 `duration_s` 是 `dt_s` 的正整数倍。支承平移速度用 m/s，绕原点的旋转速度向量用 rad/s。`applied_loads` 的每条记录给出 `body`、`distribution`（`mass` 或 `uniform`）、`t0_s`、`t1_s`、`force_N` 和 `slope_N_s`。载荷时钟从当前阶段的起点计算。

固体支持参数盒和清单资产。例如将 `solids` 中一项的几何字段设成 `"shape":"asset", "asset":"stanford_bunny", "variant":"standard"`，使用 `translate_m` 定位，并填写材料、初速和固定条件。流体 `shape` 可取 `box`、`sphere`、`cylinder`、`bridge`、`in_mesh`、`bath` 或 `film`。`in_mesh` 通过 `body` 引用采样几何，`bath` 通过 `avoid` 列出避让物，`film` 可用 `faces` 选择表面面号。

```sh
bench case build smoke_drop --arm wet --out exported_cases/drop
bench case verify exported_cases/drop
bench run exported_cases/drop --solver sphipc_cpu --with-tets
bench suite verify smoke
bench suite run smoke --solvers sphipc_cpu sphipc_cuda --with-tets
```

`case.json` 登记单位、材料、分组、涂层、驱动、时钟、相机、探针和每个二进制数组的 dtype、shape、SHA-256。`input/*.bin` 采用 C 行主序、小端、零基全局索引，液体槽位排在固体节点前。每行 `tets` 是材料单元的四个角点。`case build` 在本机 CPU 可执行文件存在时同时生成 `preflight.json`。每次原生运行都会重新检查初态净空与原生静息力，体检失败时保留报告并中止。

套件 JSON 声明 `baseline_arm`、`arms`、`solvers` 和 `varied_fields`。允许变化的路径精确到叶子，如 `physics.surface_tension` 或 `physics.equilibrium_angles.0`。所有臂先构包并逐文件验哈希，再比较输入数组、材料、驱动、机位等元数据。`expected_invariants` 可锁定独立的 `solids_sha256` 和 `initial_liquid_sha256`。每个求解器的二进制指纹也要在各臂之间保持一致。结果记录在 `runs/<suite>/<batch_id>/suite_manifest.json`。

基准项目有独立 Git 历史。`suite_manifest.json` 与 `run_meta.json` 的 `benchmark_version` 记录框架提交、工作区状态和包版本。主求解器报告的提交和可执行文件哈希另存在 `solver_version`。冒烟例的软垫使用 192 个 P1 四面体。

## 读回实验结果

`native_raw/<stage>/` 完整保留阶段输入、命令、日志、逐接受段坐标/密度、接触和载荷、拒步记录、残差、检查点和最终状态。后续阶段从前阶段最终检查点的 `x`、`v` 接续。`audit.json` 的 CCD 和翻转统计来自每个阶段的原生独立回放。`cost.json` 中 Linux RAM 是定期采样的进程 RSS，Windows 使用进程峰值工作集。CUDA 显存是求解器记录的设备分配峰值，测量范围不含驱动和 CUDA 上下文。

`standard_trajectory/` 包含 `index.json` 和独立的 NPY 字段。`F` 含初态及每个接受段端点，`n` 为节点数，`nf` 为液体容量。写入按帧进行，读取可直接使用 `numpy.load(path, mmap_mode="r")`。

| 字段 | 形状与语义 |
| --- | --- |
| `t_s`、`stage`、`outer` | `(F,)`，全局秒时钟、零基阶段号（初态为 −1）、外层端点掩码 |
| `x`、可选 `v` | `(F,n,3)`，位置和速度。原生速度来自初速及后向欧拉真实接受段的位移差分 |
| 可选 `rho`、`active_fluid` | `(F,nf)`。原生初帧密度缺测为 NaN。静态池省略掩码时全活跃，动态池必须逐帧写掩码 |
| `x_ref`、`mass`、`fixed`、`body_id` | 参考位置、节点质量、固定标志及分组 |
| `tri`、`surface_material`、`tet` | 外表面、逐面涂层、P1 四面体 |

`bench measure <run>` 计算逐接受帧质量、速度、动能、密度和碰撞单元端点 det F。`summary.json` 同时汇总完成比例、独立审计和成本，缺测项为 `null`，汇总表中显示 `N/A`。`bench preview <run>` 重建多视角图板、MP4 与曲线。`bench compare <suite_batch>` 在所有运行共同覆盖的物理区间内使用同一世界坐标范围、比例和时钟。示意图对相邻帧作线性位置插值，出生或失活按存储端点生效。指标与 Review 使用真实存储帧。

`bench export-review <run> --stride 2 --with-tets` 取每隔两个外层帧和最后一帧。二进制 PLY 保留活跃粒子的稳定 ID、速度分量、速度模和密度。OBJ 按实体与涂层分组，附 `coatings.mtl`。VTU 提供碰撞四面体的逐单元 `det_F`，P1 全段正向性证书另见 `audit.json`。在 ParaView 中打开 `solid_tet_*.vtu` 文件组，选择 `det_F` 着色并用 Clip 切剖面。在 Blender 中导入同编号 OBJ，在 Polyscope 中将同编号 PLY 作为点云读取。时间和单位见 `sequence_manifest.json`。

## 接入外部求解器

继承 `sphbench.adapters.SolverAdapter`，实现 `capabilities`、`check_available`、`prepare_input`、`run`、`export_standard_trajectory`。构造函数接收 `Paths`。在基线包的 `pyproject.toml` 登记实现后安装到同一 Python 环境。

```toml
[project.entry-points."sphbench.adapters"]
my_baseline = "my_package.adapter:MySolver"
```

`check_available` 返回可序列化的版本/设备信息，依赖缺失时抛出具体异常。`run` 保留原生文件，并写 `cost.json`。`export_standard_trajectory` 调用 `write_trajectory`，传入帧数和生成 `Frame` 的迭代器。声明可用的 `fluid`、`velocities`、`density`、`peak_vram` 等能力，并给出相应实测字段。内置默认审计仅计算线性四面体端点 det F，连续段 CCD 和翻转计数留空。具备独立审计的基线覆写 `run_audit`。失败或超时可通过 `last_accepted_time` 报告最后接受时刻。

## 算例入口与验证窗口

`bench case list` 递归发现 `cases/` 下的 JSON 和 Python 文件，文件名是唯一算例 ID。Python 构造器定义 `build_case(resolution)`，返回与 JSON 相同的字典。构造器在本地执行，可以用 Python 生成几何或计算池容量。注册的算例代码应来自可信工作区。现成示例见 [静滴](../../cases/g1_adhesion_cohesion/g1_sessile_drop.py) 和 [双喷口](../../cases/g2_mesoscale_fluid/g2_colliding_jets.py)。

```sh
bench case inspect g2_water_bell --resolution fine
bench case build g1_coating_swap --arm rigid_wettable_upper --resolution standard --out exported_cases/swap_upper
bench suite verify g2_colliding_jets --resolution fine
bench suite run g2_colliding_jets --solvers sphipc_cpu --window-s .005
bench suite run g2_stream_over_sphere --arms hydrophilic_30 hydrophobic_130 --solvers sphipc_cpu --window-s .016
```

`--window-s` 取原物理时钟的前缀，终点须落在外层边界上。速度、驱动律、发射窗、初始液量和储备槽数均沿用登记算例。省略该选项会运行所有阶段。短窗的 `completed_ratio` 以本次目标为分母，`validation_window_s` 和 `full_duration_s` 同时写入算例包和汇总。用 `--resolution` 可在相同套件上选择三档粒径。验证子集可用 `--arms`，其中须包含基线臂。

套件可继续使用 Phase 1 的公共叶路径列表，也可在 `varied_fields` 中按非基线臂登记独立列表。几何变化可登记 `input.x_ref` 等具名数组，允许该数组的字节和形状变化，数组 dtype 仍按 IR 固定检查。选用 `input.surface_material.sha256` 可只放开涂层编号。核验报告逐臂列出实际变化的叶路径，可锁定的域指纹为 `solids_sha256` 和 `initial_liquid_sha256`。`suite verify` 在本机有 CPU 求解器时还会为每个臂运行原生体检，结果见各自的 `bundles/<arm>/preflight.json`。

### 刚性表面和分区材料

Group 3 的体几何支持 `shape="sphere"`、`center`、`radius` 和每轴 `cells`，由共形立方网格映成球体并按需细分线性单元。四面体几何的 `rotate_xyz_deg` 顺序为相对世界 X、Y、Z 轴的角度，绕原点旋转后应用 `translate_m`。圆柱形液体可用 `axis` 指定轴向；`spherical_shell` 按 `inner_radius` 和 `outer_radius` 截取均匀体格点，液量由解析壳体积给出。

带微米级三角面的浸液几何可在 `bath` 中指定 `mesh_units=true`。距离计算按中位网格边长归一化，返回值仍以米计量。原生运行前的闭表面净空复核也使用上述归一化。

固体的 `fixed_bounds_m` 使用两个世界坐标角点选择夹具节点。在完成旋转和平移的参考姿态中，位于闭盒内的节点加入已有固定节点集合。可在阶段中通过 `prescribed_supports` 驱动夹具。[背部夹持的浸提算例](../../cases/g3_soft_wet_ipc/g3_armadillo_dip_lift.py)

`p1_subcells=true` 将每个四面体沿共享棱中点等分为八个直边 P1 单元，保持材料体积及平面表皮。`geometry_audit.log` 给出每条接受弦段的独立复核，`linear_collision_tet_failures` 与材料单元的正向性失败数一致。

若同套件含干态与刚体，可按非基线臂分别填写 `expected_invariants`。例如干态锁定 `solids_sha256`，夹持所有固体节点的刚体臂锁定 `initial_liquid_sha256`。湿态的颗粒与固体编号在干态移除液体前缀后会平移，固体指纹对该平移保持不变。[浸提控制定义](../../suites/g3_armadillo_dip_lift.json)

自定义预生成 P1 四面体网格可使用 `shape="tet_mesh"` 与 `file="<path>.npz"`（数组含 `x` 与 `tets`）；离散多球滴流体可使用 `shape="spheres"`、`radius` 与互不相交的 `centers` 列表。可视化与 Review 导出支持通过 `coating_colors` 按涂层编号覆写材质色，以及通过 `material_opacity` 写入 `coatings.mtl` 的不透明度 `d`（如玻璃观察窗）。实例见 [V2 玻璃腔双鸭海绵算例](../../cases/g4_hero_wet_ipc/g4_sponge_squeeze_v2.py)。

在 `solids` 中定义 `kind="wall"`。可用几何有水平有限 `plane`、`box`、开口矩形槽 `tank`、仅含侧壁的 `rim`、`sphere`、`cylinder`、开口圆杯 `cup`、带壁厚的 `tube`、锥帽靶柱 `cone_post`，以及给出 `vertices` 和零基局部 `faces` 的 `mesh`。回转几何默认沿 Y 轴，可用 `axis` 指定朝向。`cylinder_skin` 提取与软板相同的四面体外表面。壁节点全部固定，可以由 `prescribed_supports` 驱动，原生节点的占位质量遵循主仓约定。通用动能统计排除纯壁占位质量。

`coating_id` 可为单一涂层编号或与本体表面三角形同序等长的编号列表，映射到 `physics.equilibrium_angles`。体单元材料在每个实体上设置，也可用 `material_regions` 覆盖。以下块选取参考单元中心位于给定闭盒内的区域，后列区域可覆盖前项。节点质量由实际单元密度集成。

```json
{"material_regions": [{"bounds": [[0, -0.01, -0.01], [0.01, 0.01, 0.01]], "young_Pa": 180000, "density_kg_m3": 1300}]}
```

不同液体分组可用 `density_kg_m3` 设置采样质量。原生求解器的状态方程参考密度 `rho0`、运动黏度 `nu` 和表面张力仍是全局材料量。毛细管的汞样臂使用等密度、等张力、等黏度的涂层对照。

### 原生发射与流出

CPU 和显式 CUDA 适配器均声明 `emitter_outflow=true`。动态输入的原生体检必须返回 `active_particles`，旧可执行文件会在推进前收到升级提示。每个 `fluid` 中的 `shape="reserve"` 分组需要正整数 `slots`，可用 `parking_m` 指定有限的休眠坐标。其单槽质量默认是 ρ₀Δx³。构造器把初始液体和储备按登记顺序放进流体前缀，同时生成 `input/active_initial.bin`。

```json
{
  "fluid": [{"name":"jet", "shape":"reserve", "slots":256, "parking_m":[0,0.007,0]}],
  "emitters": [{"shape":"disk", "origin":[0,0.007,0], "normal":[0,-1,0], "tangent":[1,0,0],
    "p1":0.001, "p2":0, "velocity":[0,-1,0], "t_start":0, "t_end":0.006,
    "spacing":0.0005, "clearance":0.000275, "recycle":1, "pool":"jet"}],
  "outflows": [{"kind":"outside_aabb", "min":[-0.01,-0.01,-0.01], "max":[0.01,0.01,0.01], "t_start":0, "t_end":0.02}]
}
```

几何、时间和速度分别采用 m、s 和 m/s。`pool` 展开为该分组的 `slot_first` 和 `slot_count`，也可显式提供这两项。喷口槽区间须互斥。`rect` 使用 `p1,p2` 两个半宽，`disk` 使用半径和零。边界先处理流出再发射。喷口窗为半开区间，流出窗含两端。外层步长取不大于层周期 `spacing / dot(velocity, unit_normal)` 可避免积欠两层。

固定粒子算例可按阶段切换支承和载荷，后续阶段接续前一阶段的最终位置、速度。含活跃掩码、喷口或流出域的算例共用一个原生阶段，通过多条记录的时间窗启停各喷口和流出域。原生单次运行维护已用槽位、层号及外层帧号。阶段驱动的涂层对换和连续射流的完整实例分别见 [coating_swap](../../cases/g1_adhesion_cohesion/g1_coating_swap.py) 和 [water_bell](../../cases/g2_mesoscale_fluid/g2_water_bell.py)。

`native_raw/<stage>/` 保存边界输入、逐接受段 `accepted_active.u8`、`particle_events.csv`、`fluid_mass.json` 及含 `active.bin`、`used.bin`、`emitter_layers.txt` 的原生检查点。标准轨迹逐帧流写 `active_fluid.npy` 和 `born_fluid.npy`，后者也标记同一边界流出再出生的槽位。首段速度用事件中的出生位置作位移差分起点，显示插值在发生槽位复用时保留旧端点直到切换帧。具有壁反力记录的原生运行另提供 `wall_force_N.npy`，形状为 `(F, 分组数, 3)`，按接触面所属实体累加 IPC 与壁面交换反力，初始帧缺测。

`bench audit` 从原生输入和全部接受段独立重放。动态运行必须通过两类 CCD、连续翻转、发射净空四项检查。另按初态掩码、末态掩码、逐事件槽号和真实质量独立复算初始、注入、流出、末态四本账，并逐项核对原生质量报告。结果含 `spawned_particles`、`despawned_particles`、`max_active_particles`、`spawn_clearance_failures` 和 `mass_balance_error_kg`。无对应几何的顶层指标保留 N/A，原生逐阶段报告保留真实检查计数。

### 添加测量探针

`case["probes"]` 是“插件名 → 参数字典”。框架每个真实接受帧调用一次插件。返回同名数值列，缺测用 `None`。逐帧列写入 `metrics.csv`，末帧值带 `final_` 前缀进入 `summary.json`。可在 `probe.summary` 登记事件时间或用 `probe.peak` 维护峰值。所有标量进入比较表。探针通过 `frame.active_fluid` 和 `probe.fluid(frame)` 选择活跃粒子，`probe.state` 仅在本次测量内存活。内置实现见 [Group 1](../../src/sphbench/probes_group1.py)、[Group 2](../../src/sphbench/probes_group2.py)、[Group 3](../../src/sphbench/probes_group3.py)、[Group 4](../../src/sphbench/probes_group4.py)、[自由面](../../src/sphbench/probes_free_surface.py)和[软体简例](../../src/sphbench/probes_soft_cases.py)。

```python
def drop_top(probe, frame, options):
    xyz, mass = probe.fluid(frame)
    top = float(xyz[:, 1].max()) if len(mass) else None
    probe.peak("highest_y_m", top)
    return {"top_y_m": top}
```

外部包用以下 entry point 注册该函数，算例中配置 `"probes": {"drop_top": {}}`。重新执行 `bench measure <run>` 即可用保存的标准轨迹重算。

```toml
[project.entry-points."sphbench.probes"]
drop_top = "my_package.metrics:drop_top"
```

跨臂标量可以用函数属性 `drop_top.compare = compare_function` 补充。`compare_function(summaries, options)` 接收本批次的汇总行和探针参数，可为比较表追加派生列。涂层对换用它按求解器、分辨率、上板类型配对，检查两臂的断桥证据后计算上板转移率差。

## Group 1 完整 CUDA 对照与本地影片

`bench run` 默认使用 `sphipc_cuda`，省略 `--window-s` 即执行当前登记的完整时钟。复查[历史实验](../reports/group1_adhesion_cohesion.md)前先核对[输入协议](benchmarks.md#实验协议与历史结果)，尤其是涂层互换的重力和毛细管的离散。下面的 PowerShell 示例同时给出一次连续套件运行和独立运行的归档方式。

```powershell
bench suite run g1_cube_to_sphere --arms standard no_surface_tension
$verified = bench suite verify g1_cube_to_sphere
$on = bench run g1_cube_to_sphere --arm standard --no-preview
$off = bench run g1_cube_to_sphere --arm no_surface_tension --no-preview
$review = Join-Path $verified review
bench compare $verified --runs $on $off --out $review
bench preview $on --out (Join-Path $review baseline)
python scripts/common/collect_native_diagnostics.py $review
```

`compare` 核验每个归档输入的 SHA-256、基线臂、求解器二进制一致性和完整状态。目标目录直接包含 `comparison_side_by_side.mp4`、关键帧图板、曲线、CSV、`comparison_manifest.json` 与 `playback.json`。后者给出视频每一帧的物理时刻、相机和色彩模式。诊断脚本复制逐阶段原始步表、计时、拒步原因和外层帧对应表，并输出可检索的 `native_diagnostics.csv`。固定质量算例在每个阶段将原生质量报告与输入液体质量独立比对，并检查单粒子质量变化为零。

`bench compare --all-keyframe-views` 将影片配置的各个视角也排入静态图板。未指定 `comparison_views` 时，图板使用所有 `views`。逐接受帧原值保存在 `metrics.csv`，Markdown 表和 CSV 表均保留未舍入的标量。

当离散的卫星滴把主体挤得过小时，可给 `bench compare` 或下方归档脚本加 `--fixed-bounds`，按首臂的 `visualization.bounds_m` 统一固定图板与视频取景。框外粒子仍参与测量和 Review 导出。`playback.json` 记录实际取景范围与该选项。默认沿用算例的 `fit_active` 设置。

已有独立运行时，可用以下流程一次归档。输入来自同一批次的 `bundles`，全部运行目录位于该批次下。脚本检查原生逐段审计与质量账，按同窗比较，合并各臂完整指标时序，导出含四面体的 Review 并记录 SHA-256。外部适配器不具备的原生诊断留空。显式选择部分轨迹时，比较清单和索引通过 `omitted_arms` 与 `omitted_solvers` 记录未纳入的臂和求解器。省略 `--remeasure` 将沿用既有测量。Windows 上用较短的运行根目录，给长算例名和深层检查点留出路径空间。

```powershell
$name = 'g1_oscillating_drop'
$batch = bench suite verify $name --runs-root runs/s
$spec = (Get-Content (Join-Path $batch suite_manifest.json) -Raw | ConvertFrom-Json).definition
$runs = foreach ($arm in $spec.arms) {
    foreach ($solver in $spec.solvers) {
        bench run (Join-Path $batch "bundles/$arm") --solver $solver --no-preview --runs-root $batch
    }
}
python scripts/common/archive_comparison.py $batch @runs --target (Join-Path $batch compact) --remeasure
```

### 证据文件与交付核验

输入指纹 `case_sha256` 按 IR 的规范化 JSON 计算，并包含各输入数组的字节哈希。文件字段（例如 `curves_sha256` 和 `gallery_sha256`）按**实际字节**计算 SHA-256，换行也参与校验。新归档的 JSON、曲线和对比表使用 UTF-8、LF。已有索引引用的历史快照由 [Git 属性](../../.gitattributes)保留原字节。新增报告时，先确认文件在 Git 转换前后字节相同，保留原始运行指纹。

[交付核验工具](../../scripts/common/verify_delivery.py)支持两种检查。`--inputs-only` 在临时目录用当前代码重建输入，对照已发布的逐臂指纹和三档受控差异指纹，不依赖原始轨迹。提供运行目录时，工具从套件索引、原始运行目录和三档构包索引重算 `runs.csv`、`verification.csv` 和 `totals.json`。它按已归档的套件定义复核受控差异，按接受段检查已有审计与迭代记录，并核对 Review 文件、时钟和视频帧数。目录名以 `_pilot` 结尾的比较只做核验。默认逐字段比较已发布表格，指定 `--out` 时将重算结果写入新目录。详见[完整命令与数据依赖](../reports/dec12.md#如何复查)。

液体 `shape="ellipsoid"` 需要三个以 m 计的正半轴 `semiaxes` 和质心 `center`。按等间距直角格点截取，单粒质量由解析椭球体积均分。自由滴的 `oscillating_drop` 约定初始长轴沿 X。

### 壁面与喷口

坐标系为 Y 向上。`tank` 保留底面，`rim` 只有侧面，二者绕序均朝向槽内。`cup` 由 `radius`、`height`、`center`、`sections` 描述，底部与侧壁朝内且顶部开放。`bath.radius_m` 可将原有浴池格点限制在以包围盒中心为轴的圆盘内，`avoid` 继续按封闭实体的有符号距离筛选。

`tube` 的 `radius` 与 `outer_radius` 是内外半径。`inner_coating_id` 仅覆盖内侧径向面，两个环形端面及外壁使用 `coating_id`（默认 0）。`axial_segments` 可细分长管。`nozzle()` 归一化任意非零方向并构造正交切向，在上游设置有厚度的实体封盖。`cone_post` 以帽沿圆心定位，`radius` 为帽半径，`cap_angle_deg` 从水平面量起，`stem_radius`、`height` 和 `rim_thickness_m` 分别控制支撑杆半径、帽沿到底面的距离和边厚。

### 视角、颜色与指标标注

`bench compare <suite> --all-keyframe-views --detail-time-s <秒>` 可在并排关键帧及影片之外生成 `comparison_detail.png`。近景使用每个臂在同一外步端点的真实几何，根据各臂所有四面体的合并包围盒统一取景，在各个配置视角显示相同的物理尺度。`playback.json` 记录其取景范围和时刻。归档脚本也接受 `--detail-time-s`，例如包膜软球可取 `0.006` 看压扁过程。对于两个宽高比都至少为 3 的长条视角，影片把每臂的两个投影放在同一行，保留长窗分离所需的水平空间。

```json
{
  "views": ["slice_xy", "yz", "iso"],
  "bounds_m": [[-0.004,-0.004,-0.004],[0.004,0.004,0.004]],
  "preview_fps": 24, "playback_s": 5, "fit_active": true,
  "slice_z_m": 0, "slice_half_width_dx": 1,
  "color_by": "group", "view_colors": {"slice_xy":"density","yz":"speed"},
  "density_ratio_range": [0.65,1.10], "speed_range_m_s": [0,0.5],
  "overlay": [{"field":"sphericity","label":"Sphericity"}]
}
```

`xy`、`xz`、`yz`、`iso` 投影整场。`slice_xy` 显示中心面两侧指定厚度内的粒子，以及三角面和中心面的真实交线。相机在一次对照的所有臂和时刻固定，默认扩展给定范围以纳入共同时间区间的活跃粒子，`fit_active: false` 可锁定原始范围。图中位置单位为 mm。默认播放 24 fps、5 秒，帧数上限取所有臂共同覆盖的最少真实外层帧数。外层时钟一致时直接抽取端点。时钟不同时位置、速度、密度作显示插值，离散归属与指标取最近已接受端点。出生、失活和同槽复用均在真实端点生效。

`group` 使用流体分组色，可由 `body_colors` 覆写。`density` 显示 ρ/ρ₀，`speed` 显示 m/s，量程在全部对照臂共用，灰色表示缺测。`owner` 读取测量阶段逐接受帧、逐槽写出的 `coating_owner.npy`。互斥归属沿用连通分量与当帧变形三角面，编码按 `free/lower/upper/bridge/rim/lower_rim/upper_rim/bridge_rim` 排列，255 为非活跃槽。对旧涂层轨迹先运行 `bench measure` 即可生成归属场。`overlay` 可引用任一逐帧指标，可选 `label`、`scale`、`unit` 控制显示。各组现行报告见 [Group 1](../reports/group1_adhesion_cohesion.md)、[Group 2](../reports/group2_mesoscale_fluid.md)、[Group 3](../reports/group3_soft_wet_ipc.md) 与 [Group 4 V2](../reports/group4_sponge_squeeze_v2.md)。

## 与主求解器参数同步注意事项

当 `sphandipc` 主求解器改动默认表面能参数或互斥截断时，请同步检查以下两处：
- [catalog_defaults.py](../../src/sphbench/catalog_defaults.py) 与 [native.py](../../src/sphbench/adapters/native.py)：默认下发 `surface_support_ratio=3`、`surface_smoothing=0.05`、`surface_area_scale=4.67`、`repulsion_cutoff_ratio=0.80` 到 `physics.ini`，会覆盖求解器编译默认；
- [drop_physics.py](../../src/sphbench/drop_physics.py)：自由滴中心球维里压差探针在 Python 侧重建压力、表面能与互斥键力，若求解器势函数或截断变动须同步校准。

## 展示视频与离线渲染工具约定

- **视频不进 Git**：`.gitignore` 忽略全部 `*.mp4`、`*.mov` 与 `*.gif`。跑出高质量展示视频后，可在本地报告目录（`docs/reports/...`）保留副本以便本地点击报告链接播放，同时建议拷贝一份到仓外统一目录（如 `../showcase_videos/`）方便后续汇总论文补充视频，不要向 `.gitignore` 追加视频白名单。
- **离线渲染依赖放仓外**：Mitsuba 3、PyMCubes 与 OIDN 等大型渲染工具统一置于仓外目录（如 `../tools/`），通过 `PYTHONPATH` 与 `--oidn` 传给 `scripts/group4/` 中的渲染脚本，不要放进 `tmp/` 或提交入库。
