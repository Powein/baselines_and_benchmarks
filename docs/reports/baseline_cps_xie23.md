# Xie 等的 Contact Proxy Splitting 复现与软体耦合对照

2026-12-12 · [运行、参数与审计索引](baseline_cps_xie23/index.json) · [逐接受段曲线，SI 单位](baseline_cps_xie23/curves.csv) · [适配器](../../plugins/cps/) · [整组复跑](../../scripts/cps/reproduce.py)

**找回了项目原有的 CPS 复现。** 历史 CPU 程序和新建的观测版本在运动界面算例的 11 个检查点上位置、速度逐字节一致。本轮双软片与溃坝共留存 19 条运行记录，其中 17 条完成全窗并通过质量及几何审计，另有两条保留到求解中止前的最后一个接受段。数据包含共享的本仓基准运行和 CPU / GPU 复核，不能当作 19 个独立样本。

同一组基础网格双软片还用于[重调 Sticky IPC 后的形状对照](baseline_sticky_ipc.md)。[同钟图](baseline_sticky_ipc/strips.png)同时展示 CPS、原生零张力、干黏附和亲水双片的尖端间隙，单独比较闭合程度接近时的中部形状。

对写作最有用的观察有两点。第一，打开当前模型的表面能与润湿后，两档网格都出现短时固固屏障激活，末帧仍有液桥。关张力后，历史和当前模型均未观察到这种现象。第二，固定粗网格只改时间步，CPS 与当前零张力解的最小间隙排序会反转。两种求法及两档时间步的读数见[单独改变时间步](#单独改变时间步)，归因留待复查。

![两档网格的片尖间隙、独立时间步控制和挡板尖端位移](baseline_cps_xie23/observations.png)

## 1. 来源和实现核对

文献为 Xie、Li、Yang、Jiang 的 [A Contact Proxy Splitting Method for Lagrangian Solid-Fluid Coupling](https://doi.org/10.1145/3592115)，参见[作者正文](https://math.ucla.edu/multiples/publication/sph_ipc_siggraph.pdf)式 (24)–(25)、算法 1 及[补充材料](https://math.ucla.edu/multiples/publication/sph_ipc_supp.pdf)。这里采用项目自行实现的两阶段版本，未使用作者可执行程序，未复现三阶段扩展或原论文的全部场景。

从本地求解器历史 `922e71a:HANDOFF.md` 找到 `solver-cps-motion-v1` 的记录。构建固定到 `e9e4f94ea06682043487a47547cd84483034333b`，无需依赖仍存在的标签。从本地历史单独检出源码，[补丁](../../plugins/cps/trace.patch)仅修改 `benchmarks/cpu_adapter.cpp`。它分离旧求解配置与当前回放配置，记录所有接受段的位置、密度、物理时间和外帧归属，支持将 CFL 子步截到下一个输出时刻。未修改旧求解核或现行求解器。对照求解器为 `a2290ee9b5896357a0bcf65e3392b7170ec52642`。

| ID | 做了什么 | 用途 |
|---|---|---|
| `cps_xie23` | 流体步使用半份流固势在步初的二阶 Taylor 展开，固体耦合步处理另半份流固势、弹性和固固接触。保留原代理 Hessian | 固定共同外步的分裂对照 |
| `cps_xie23_cfl` | 保留同一代理，按步初液体最大速率将子步限制到 `0.4 d / vmax` 和剩余外步时间内 | 正文采用 CFL 和上限，0.4 是本地选值 |
| `cps_xie23_psd` | 对代理 Hessian 做半正定投影，固定外步 | 历史工程变体，单列投影影响 |
| `cps_joint_control` | 用历史能量与全隐式 Euler 联合求解 | 同一旧模型内隔离分裂效应 |
| `sphipc_cuda` | 当前联合求解，分别跑零张力和亲水臂 | 在当前模型内隔离表面能与润湿 |

### 检查点回归

使用外部冻结的 `cps-motion-20261119-a` 中的 `InterfacePlate/sweep`、原求解输入及干净的 `verified-bin/sphipc_next_host.exe`。128 粒子、4,608 个四面体、48 个接受步，每步均有代理项及可动流固项。11 次存盘覆盖初态和终态，位置、速度二进制相同。公共表中的非计时数值相同，包括 291 条线性求解记录。按位置独立重算 6,144 个密度样本，最大绝对差 9.10 × 10⁻¹³ kg/m³。历史构建 CTest 通过 7/7。

[实测构建检查点](baseline_cps_xie23/checkpoints.json)和[最终构建检查点](baseline_cps_xie23/checkpoints_final.json)分别保留二进制指纹。初版记录的失败行 `actual_dt_s` 可能是步长上限，统计仅使用 `accepted=1` 的段。最终补丁把未接受步的该字段置零，重新跑了检查点回归。索引保留各次实验实际使用的构建哈希。

## 2. 参数与测量口径

- 同档同臂从同一 IR v2 输入读取初始位置、速度、质量、固定节点、表面和 P1 四面体材料。校验全部输入字段及固体、初始液体哈希。亲水臂相对零张力臂仅改 `physics.surface_tension`，半步实验仅改 `stages.0.dt_s`。CPS 明确拒绝非零表面张力、不等粒子质量、移动支承、外加载荷、发射和流出。
- 两场景均取 ρ₀ = 1,000 kg/m³、重力 −9.81 m/s²、无摩擦。双软片和挡板分别用 ν = 10⁻⁵、10⁻⁶ m²/s。旧 `kI` 取输入体积模量 200,000 Pa 的数值，作用于线性化 J 的双边二次势。旧 `gamma=0.5` 是接触势分配比例，与物理表面张力无关。旧解使用三次样条密度、Spiky 梯度、支撑半径 2d 和名义体积 d³。保留双片输入总质量后，两档的每粒 `m/(ρ₀d³)` 分别为 0.96664 和 1.00980。
- 旧流固屏障采用粒子面积及 κ = 10⁷，激活距离为 0.3d。当前模型采用 `wall_peak` 的 2,560 Pa 和材料固固接触。旧模型没有现行的单独排斥、壁面密度补全、壁面黏性、体黏性剪切修正和表面能。相同输入不能保证压力、接触力或黏性耗散相同。每次运行将差异写入 `native_raw/parameter_mapping.json`。
- 采用当前 CPU 程序检查公共输入的接触健康，并独立回放接受段。所有完整运行的流固 CCD 命中、固固 CCD 命中、四面体翻转分别为 0/0/0，质量预算通过。固固屏障激活表示进入接触作用范围，与穿透事件分开统计。CPU、混合后端与当前 CUDA 求解并存，机器同时进行其他实验。保留开销原始数据，缺失的显存等量标记 N/A，不据此排序性能。

## 3. 双软片及液桥

[原始算例](../../cases/g3_soft_wet_ipc/g3_elastocapillary_clumping.py)的内侧自由边初始间隙为 2.4 mm，液体总质量 19.302 mg，观察至 100 ms。base 有 312 个粒子、3,840 个四面体，0.4 ms × 250。standard 有 1,008 个粒子、12,960 个四面体，0.2 ms × 500。间隙取两条变形自由边折线的最近距离，弯曲量取全片节点的最大横向位移。表中数值来自全部接受段端点，CFL 臂的极值也落在公共外帧上。

| 网格 | 方法 | 最小间隙 mm | 终态间隙 mm | 峰值弯曲 mm | 首次固固激活 ms |
|---|---|---:|---:|---:|---:|
| base | CPS 固定步，CPU | 2.26094 | 2.27573 | 0.07875 | 无 |
| base | CPS CFL，CPU | 2.25224 | 2.26944 | 0.07758 | 无 |
| base | CPS 投影，CPU | 2.26110 | 2.27584 | 0.07859 | 无 |
| base | 历史联合解，CPU | 2.25856 | 2.27377 | 0.07974 | 无 |
| base | 当前联合解，零张力 | 2.20791 | 2.20791 | 0.13569 | 无 |
| base | 当前联合解，亲水 30° | 0.10725 | 0.38088 | 1.24746 | 16.0 |
| standard | CPS 固定步，CUDA+CPU | 2.16278 | 2.16278 | 0.17122 | 无 |
| standard | 当前联合解，零张力 | 2.25084 | 2.25084 | 0.12756 | 无 |
| standard | 当前联合解，亲水 30° | 0.06961 | 0.28028 | 1.26680 | 17.0 |

固定步 CPS 在 base 上有 11 个接受步触发代理，最大步初 CFL 数约 1.018。CFL 版本在相同 250 个外帧间走了 467 段，最大步初 CFL 数约 0.400。固定步便于同时钟对比，不能替代自适应结果。base 固定步的 CUDA+CPU 复核在表列精度上和 CPU 一致。

亲水臂 σ = 0.072 N/m。原生 `ss_active_terms` 在 base 的 16.0、16.4 ms 为 47、29，standard 的 17.0、17.2、17.4 ms 为 18、16、6，其余接受段端点为零。两档均为短暂接触，100 ms 时两片已分开。按粒子间距不超过 1.65d 构造连通分量，以距每片表面 0.95d 内的粒子判定归属。两片共同接触的液体在亲水臂终态为 19.302 mg，所有零张力臂终态均为 0。质量归属是几何观测，未用来推断压力。

![加密网格 17 ms 首次激活时的三个真实外帧](baseline_cps_xie23/wet_bridge_standard_contact.png)

[粗网格首次激活](baseline_cps_xie23/wet_bridge_base_contact.png) · [粗网格三路关键帧](baseline_cps_xie23/wet_bridge_base.png) · [加密网格三路关键帧](baseline_cps_xie23/wet_bridge_standard.png) · [粗网格零张力全表](baseline_cps_xie23/cps_bridge_base_table.csv) · [加密网格零张力全表](baseline_cps_xie23/cps_bridge_standard_table.csv)

### 单独改变时间步

同时加密几何和时间会混淆两者的影响。保持 base 的全部材料和几何数组，在 100 ms 内只把外步从 0.4 ms 改到 0.2 ms，比较最小间隙。每列在两次运行中使用同一后端。

| 外步 | CPS，CPU | 历史联合解，CPU | CPS，CUDA+CPU | 当前零张力，CUDA |
|---|---:|---:|---:|---:|
| 0.4 ms | 2.26094 mm | 2.25856 mm | 2.26094 mm | 2.20791 mm |
| 0.2 ms | 2.08473 mm | 2.07965 mm | 2.08473 mm | 2.20248 mm |

历史方程内两种求法的最小间隙分别相差 2.38 和 5.08 μm。相比之下，单独减半时间步使混合后端的 CPS 最小间隙减少 176.21 μm，当前零张力解减少 5.43 μm。跨模型的间隙排序随步长反转，无法凭单一分辨率的终帧判定谁更准确。这里没有外部真值，也未据两点估计收敛阶。

## 4. 无张力溃坝冲击柔性挡板

[挡板算例](../../cases/g3_soft_wet_ipc/g3_dam_baffle.py)选 `soft/base`，1,280 粒子，480 个四面体，2 ms × 200。首次接近按粒子距挡板表面不超过 1.25d 计，尖端位移取顶部节点平均的水平位移。

| 方法 | 有效时间 ms | 接受段 / 外帧 | 首次接近 ms | 峰值位移 mm | 峰值时刻 ms |
|---|---:|---:|---:|---:|---:|
| CPS 固定步 | 84.000 | 42 / 42 | — | — | — |
| CPS CFL | 83.099 | 61 / 41 | — | — | — |
| CPS 投影，CPU | 400 | 200 / 200 | 70 | 2.06830 | 114 |
| CPS 投影，CUDA+CPU | 400 | 200 / 200 | 70 | 2.06830 | 114 |
| 当前联合解，CUDA | 400 | 200 / 200 | 60 | 3.86488 | 112 |

原始代理固定步在第 43 次尝试出现 PCG 对角块非正定，CFL 在第 62 次尝试检测到非正曲率。两次均保留失败信息、最后检查点及所有接受段。单独回放到 84.000 和 83.099 ms，前缀均为 0/0/0。CFL 还包含第 41 帧后的已接受子步。两条记录均为 `partial`，不补齐尾段，不参加全窗统计。这是本地实现与该线性求解配置的中止记录，无法推及原论文程序。

投影版 CPU 的 197 步有代理项，163 步有可动流固项。三条完整轨迹的挡板底部穿越计数均为零。接触力标度、密度模型和求解策略均有差异，位移差距不能只归因于分裂。

[挡板关键帧](baseline_cps_xie23/cps_dam_base_keyframes.png) · [位移曲线](baseline_cps_xie23/cps_dam_base_curves.png) · [完整运行指标](baseline_cps_xie23/cps_dam_base_table.csv)

## 5. 复跑和证据

在基准仓根目录运行 PowerShell。按[工作流](../guides/workflow.md)准备本仓虚拟环境和现行 `sphipc_cpu`、`sphipc_cuda`。历史重建还需要保有上述提交的本地求解器 Git 仓库、其 Windows `.tools` 工具链、CPM 缓存和 `external` 依赖。只安装插件不会下载旧源码。[构建脚本](../../plugins/cps/build.ps1)校验历史提交与补丁后的源文件 SHA-256，拒绝其他源码修改。

```powershell
& ./plugins/cps/build.ps1
$py = "./.venv/Scripts/python.exe"
$bench = "./.venv/Scripts/bench.exe"
& $py -m pip install --no-build-isolation --no-deps -e ./plugins/cps
& $bench solvers check
& $py scripts/cps/reproduce.py --verify-only
& $py scripts/cps/reproduce.py
```

默认在仓外 `../baselines/cps-xie23` 单独构建。若指定其他目录，构建参数 `-CpsRepo` 与环境变量 `SPHBENCH_CPS_REPO` 需指向同一位置。单跑默认选择 `build/sphipc_next_host.exe`，设置 `SPHBENCH_CPS_BIN` 可换程序。整组脚本在子进程环境中按上表选择两个历史程序，需要 CUDA。路径较长的 Windows 工作区可用 `--out` 指定短目录。每次整组运行在新目录保存三组套件、附加运行、`sources.json`、`report` 和 `wet_bridge`。也可以仅执行一组。

```powershell
& $bench suite verify plugins/cps/suites/cps_bridge.json
& $bench suite run plugins/cps/suites/cps_bridge.json
& $bench suite run plugins/cps/suites/cps_dam.json
$env:SPHBENCH_CPS_BIN = (Resolve-Path ../baselines/cps-xie23/build/sphipc_next.exe).Path
& $bench suite run plugins/cps/suites/cps_bridge.json --resolution standard --solvers sphipc_cuda cps_xie23
```

`bench suite` 只比较共同支持的零张力臂。整组脚本另外运行两条亲水臂、半步长、后端复核和两次原代理挡板测试。[汇总脚本](../../scripts/cps/summarize.py)接收 `--comparisons` 后的三个完整套件目录、`--extra` 后的附加运行目录、`--out` 和 `--video-root`，对照输入、时钟、端点、审计与探针记录。三路视频使用共同视野，首次激活图取实际记录的同一时刻。详情由亲水臂的测量时间选取。CPS 不具备润湿能力，图中只放它的零张力轨迹。

历史检查点复核另需原始归档，设置 `CPS_MOTION_ARCHIVE` 指向含 `verified-bin`、`interface-load` 和 `verify-load-sweep` 的目录。归档缺失时仍可运行上述受控比较。

```powershell
& $py scripts/cps/check_checkpoints.py --archive $env:CPS_MOTION_ARCHIVE --trace ../baselines/cps-xie23/build/sphipc_next_host.exe --out runs/cps_check_new --report runs/cps_check_new/result.json
```

本次实测采用分批执行，复用已完成且通过输入哈希和审计校验的基准臂。完整运行的每一行可从 `index.json` 按 `id` 对应 `curves.csv`，批次、视频和可执行程序的哈希也在索引中。大体积原始轨迹与 MP4 留在本机 `runs`，本次三路视频位于 `runs/c2/wet_bridge/{base,standard}/comparison_side_by_side.mp4`。复跑入口把同样的步骤集中到新目录，不依赖这些运行 ID。
