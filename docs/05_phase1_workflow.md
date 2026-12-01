# Phase 1 运行与扩展手册

## 两端安装和数据位置

使用 Python 3.12 的虚拟环境，在项目根执行 `python -m pip install -e ".[assets,test]"`。只做求解与后处理时可以安装 `python -m pip install -e .`。`bench` 与 `python -m sphbench` 使用同一个入口。Linux 的 PyMeshLab 二进制包使用系统 OpenGL 库，渲染示意图使用无窗口的 Agg 后端。

| 环境变量 | 默认位置或用途 |
| --- | --- |
| `SPHBENCH_ROOT` | 本项目根目录，包含 `cases/`、`suites/`、`assets/manifest.json` |
| `SPHBENCH_ASSETS_ROOT` | `<root>/assets`，保存 `raw/` 和 `processed/` |
| `SPHBENCH_RUNS_ROOT` | `<root>/runs`，也可逐次传 `--runs-root` |
| `SPHBENCH_SOLVER_ROOT` | `<root>/../sphandipc` |
| `SPHBENCH_SPHIPC_CPU` | 主仓 `build/sphipc_benchmark_cpu[.exe]` |
| `SPHBENCH_SPHIPC_CUDA` | 主仓 `build/sphipc_next[.exe]`，显式传 `--backend cuda` |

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

预处理接受 PLY、OBJ、STL、OFF 和含三角表面的 MSH。管线执行减面、补洞、各向同性重网格、外法向检查、旋转和米制归一化。外壳底面中心落在原点，Y 轴向上。`standard` 扫描模型另做登记格距的零等值面重采样，细于该格距的表面特征可能被平滑。TetGen 生成质量约束 P1 单元，`base` 保存 P1，`standard` 共享六条边的中点形成 P2/P0。每个宏元对应八个正向碰撞子四面体。

质量报告包括最小和最大体积、总体积、最短表面边、最小表面三角形高、四面体 mean ratio 的最小值及 5% 分位数。P1、P2 碰撞网格都要求单元体积大于 `1e-15 m³`，表面高大于变体登记的下限。mean ratio 在正四面体上为 1，默认下限为 0.04。`max_volume_m3` 是传给体网格器的目标值，报告中的最大体积是实测值。

`sphbench.assets.fluid_sampler` 的函数返回 `Samples(x, volume_m3)`。`particle_mass(rho)` 把液量均分到粒子。盒、球、Y 轴圆柱和抛物线半径液桥使用解析体积。网格填充与避障液池采用保留的格点数乘以 `dx³`。液膜按选面面积和厚度计量，按指定面外法向分层，并按全表面带符号距离裁剪。网格查询按批进行。只用于定义液体形状的封闭几何可写在 `sampling_surfaces` 中。

## 新增算例和对照

复制 [smoke_drop.json](../cases/smoke_drop.json) 到 `cases/<case_id>.json`。位置、间隙和粒径用 m，速度用 m/s，重力用 m/s²，密度用 kg/m³，应力用 Pa，时间用 s。每个阶段的 `duration_s` 是 `dt_s` 的正整数倍。支承平移速度用 m/s，绕原点的旋转速度向量用 rad/s。`applied_loads` 的每条记录给出 `body`、`distribution`（`mass` 或 `uniform`）、`t0_s`、`t1_s`、`force_N` 和 `slope_N_s`。载荷时钟从当前阶段的起点计算。

固体支持参数盒和清单资产。例如将 `solids` 中一项的几何字段设成 `"shape":"asset", "asset":"stanford_bunny", "variant":"standard"`，使用 `translate_m` 定位，并填写材料、初速和固定条件。流体 `shape` 可取 `box`、`sphere`、`cylinder`、`bridge`、`in_mesh`、`bath` 或 `film`。`in_mesh` 通过 `body` 引用采样几何，`bath` 通过 `avoid` 列出避让物，`film` 可用 `faces` 选择表面面号。

```sh
bench case build smoke_drop --arm wet --out exported_cases/drop
bench case verify exported_cases/drop
bench run exported_cases/drop --solver sphipc_cpu --with-tets
bench suite verify smoke
bench suite run smoke --solvers sphipc_cpu sphipc_cuda --with-tets
```

`case.json` 登记单位、材料、分组、涂层、驱动、时钟、相机、探针和每个二进制数组的 dtype、shape、SHA-256。`input/*.bin` 采用 C 行主序、小端、零基全局索引，液体槽位排在固体节点前。`tet10` 节点顺序是四角点及 `01,02,03,12,13,23` 六条边中点。`case build` 在本机 CPU 可执行文件存在时同时生成 `preflight.json`。每次原生运行都会重新检查初态净空与原生静息力，体检失败时保留报告并中止。

套件 JSON 声明 `baseline_arm`、`arms`、`solvers` 和 `varied_fields`。允许变化的路径精确到叶子，如 `physics.surface_tension` 或 `physics.equilibrium_angles.0`。所有臂先构包并逐文件验哈希，再比较输入数组、材料、驱动、机位等元数据。`expected_invariants` 可锁定独立的 `solids_sha256` 和 `initial_liquid_sha256`。每个求解器的二进制指纹也要在各臂之间保持一致。结果记录在 `runs/<suite>/<batch_id>/suite_manifest.json`。

基准项目有独立 Git 历史。`suite_manifest.json` 与 `run_meta.json` 的 `benchmark_version` 记录框架提交、工作区状态和包版本。主求解器报告的提交和可执行文件哈希另存在 `solver_version`。首次短窗验收使用 19 个液体粒子、24 个 P2/P0 宏元和 192 个碰撞子单元。开启和关闭张力的 CPU/CUDA 四次运行均覆盖 2.5 ms、10 个接受段，独立流固 CCD、固固 CCD、翻转失败数均为 0。

## 读回实验结果

`native_raw/<stage>/` 完整保留阶段输入、命令、日志、逐接受段坐标/密度、接触和载荷、拒步记录、残差、检查点和最终状态。后续阶段从前阶段最终检查点的 `x`、`v` 接续。`audit.json` 的 CCD 和翻转统计来自每个阶段的原生独立回放。`cost.json` 中 Linux RAM 是定期采样的进程 RSS，Windows 使用进程峰值工作集。CUDA 显存是求解器记录的设备分配峰值，测量范围不含驱动和 CUDA 上下文。

`standard_trajectory/` 包含 `index.json` 和独立的 NPY 字段。`F` 含初态及每个接受段端点，`n` 为节点数，`nf` 为液体容量。写入按帧进行，读取可直接使用 `numpy.load(path, mmap_mode="r")`。

| 字段 | 形状与语义 |
| --- | --- |
| `t_s`、`stage`、`outer` | `(F,)`，全局秒时钟、零基阶段号（初态为 −1）、外层端点掩码 |
| `x`、可选 `v` | `(F,n,3)`，位置和速度。原生速度来自初速及后向欧拉真实接受段的位移差分 |
| 可选 `rho`、`active_fluid` | `(F,nf)`。原生初帧密度缺测为 NaN。静态池省略掩码时全活跃，动态池必须逐帧写掩码 |
| `x_ref`、`mass`、`fixed`、`body_id` | 参考位置、节点质量、固定标志及分组 |
| `tri`、`surface_material`、`tet`、可选 `tet10` | 外表面、逐面涂层、碰撞四面体和 P2/P0 宏元 |

`bench measure <run>` 计算逐接受帧质量、速度、动能、密度和碰撞单元端点 det F。`summary.json` 同时汇总完成比例、独立审计和成本，缺测项为 `null`，汇总表中显示 `N/A`。`bench preview <run>` 重建多视角图板、MP4 与曲线。`bench compare <suite_batch>` 在所有运行共同覆盖的物理区间内使用同一世界坐标范围、比例和时钟。示意图对相邻帧作线性位置插值，出生或失活按存储端点生效。指标与 Review 使用真实存储帧。

`bench export-review <run> --stride 2 --with-tets` 取每隔两个外层帧和最后一帧。二进制 PLY 保留活跃粒子的稳定 ID、速度分量、速度模和密度。OBJ 按实体与涂层分组，附 `coatings.mtl`。VTU 提供碰撞四面体的逐单元 `det_F`，P2 全域段证书另见 `audit.json`。在 ParaView 中打开 `solid_tet_*.vtu` 文件组，选择 `det_F` 着色并用 Clip 切剖面。在 Blender 中导入同编号 OBJ，在 Polyscope 中将同编号 PLY 作为点云读取。时间和单位见 `sequence_manifest.json`。

## 接入外部求解器

继承 `sphbench.adapters.SolverAdapter`，实现 `capabilities`、`check_available`、`prepare_input`、`run`、`export_standard_trajectory`。构造函数接收 `Paths`。在基线包的 `pyproject.toml` 登记实现后安装到同一 Python 环境。

```toml
[project.entry-points."sphbench.adapters"]
my_baseline = "my_package.adapter:MySolver"
```

`check_available` 返回可序列化的版本/设备信息，依赖缺失时抛出具体异常。`run` 保留原生文件，并写 `cost.json`。`export_standard_trajectory` 调用 `write_trajectory`，传入帧数和生成 `Frame` 的迭代器。声明可用的 `fluid`、`velocities`、`density`、`peak_vram` 等能力，并给出相应实测字段。内置默认审计仅计算线性四面体端点 det F，连续段 CCD 和翻转计数留空。具备独立审计的基线覆写 `run_audit`。失败或超时可通过 `last_accepted_time` 报告最后接受时刻。

Phase 1 已保留 `emitters`、`outflows`、`active_initial` 及逐帧动态掩码的 IR/轨迹契约。原生适配器的 `emitter_outflow` 当前为 `false`，接入 Phase 0 时需要同时验证原生的发射记录、阶段检查点及带活跃掩码的独立审计。
