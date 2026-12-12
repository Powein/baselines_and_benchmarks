# Liu 等 2026 · PeriDyno 自由面基线

**已跑通作者公开的统一流体 CUDA 核及现有方块变球算例。** 两档分辨率各完成零重力 36 ms 的 4 条同输入轨迹，另各补 1 条高强度轨迹。最值得保留的发现是，增大 PeriDyno 的成对作用强度能让液滴迅速变圆，同时可能带来很高的局部密度。只按末帧球度挑参数会掩盖这一差异。

[运行索引与指纹](baseline_peridyno_liu26/index.json) · [十条轨迹的外层采样](baseline_peridyno_liu26/curves.csv) · [base 四臂指标](baseline_peridyno_liu26/comparison_table.csv) · [standard 四臂指标](baseline_peridyno_liu26/standard_comparison_table.csv) · [复现插件](../../plugins/peridyno)

## 方法来源和范围

采用 Shusen Liu 等的 [SIGGRAPH 2026 论文](https://doi.org/10.1145/3799902.3811196)（[作者 PDF](https://peridynamics.com/publications/2026-Liu-NUV.pdf)）。[作者组代码入口](https://peridynamics.com/publications.html) 指向 PeriDyno 的 [UnifiedFluid 示例](https://github.com/peridyno/peridyno/tree/f4397b9c02a9941649c8bde0063f6abd294e82bd/examples/Cuda/UnifiedFluid)。锁定 1.5.0 的 `f4397b9c02a9941649c8bde0063f6abd294e82bd`。本地构建脚本只接受该提交的干净工作区，读取 [统一求解器](https://github.com/peridyno/peridyno/blob/f4397b9c02a9941649c8bde0063f6abd294e82bd/src/Dynamics/Cuda/ParticleSystem/SIUnifiedFluid/SemiImplicitUnifiedFluidSolver.cu) 第 37–178、262–481 行与 [求和密度](https://github.com/peridyno/peridyno/blob/f4397b9c02a9941649c8bde0063f6abd294e82bd/src/Dynamics/Cuda/ParticleSystem/Module/SummationDensity.cu) 第 55–84 行。直接编译这些核、上游向量矩阵与 Spiky 核。上游使用 [Apache-2.0](https://github.com/peridyno/peridyno/blob/f4397b9c02a9941649c8bde0063f6abd294e82bd/LICENSE)，基准仓仅保存提取脚本、自写驱动与适配器。生成的头文件、许可证副本和可执行文件留在仓外构建目录。

[无界面驱动](../../plugins/peridyno/native/driver.cu) 实现数组视图、GPU 哈希邻域、外层调度及二进制读写。邻域包含自身，在步初按 `r < 3 dx` 构建并在内迭代保持不变，单粒子超过 256 个邻居即报错。保留输入顺序，关闭场景重排与容器。首次密度用步初坐标，第一轮源项用预测坐标，依次叠加密度、黏性和表面张力并解局部 3×3 系统。端点重新计算密度供观测。使用上游示例的 FP32、Spiky、双向成对函数、20 次固定迭代与 κ=1、λ=0.2、μ=0。GPU 原子加法和邻居顺序可能引起末位差异。当前证据覆盖公开实现中的自由面分支，尚未做完整图形引擎逐帧一致性验证，也没有重现原文全部场景。

只接收等质量 `rho0 * dx³`、全活动、单阶段的纯流体。刚壁、软体、涂层、受驱支承、发射与流出均拒收。不得把它用于固体 CCD、防翻转、涂层或残液归属比较。

## 受控量与标定边界

直接使用 [g1_cube_to_sphere](../../cases/g1_adhesion_cohesion/g1_cube_to_sphere.py) 的 4 mm 立方体、初速零、零重力、ρ₀=1,000 kg/m³，总质量 64 mg。每档共用输入二进制和 `initial_liquid_sha256`。外层时钟为 base 0.25 ms × 144，standard 0.125 ms × 288。主套件的 standard / no_surface_tension 只改变 `physics.surface_tension`。两个求解器的每个开启或关闭臂读取同一份 IR。

PeriDyno 的参数需要另外声明。以 [GL_SurfaceTension](https://github.com/peridyno/peridyno/blob/f4397b9c02a9941649c8bde0063f6abd294e82bd/examples/Cuda/UnifiedFluid/GL_SurfaceTension/main.cu) 的 0.08 原生边长为参照，选 1 原生长度单位 = 0.05 m，1 原生时间单位 = 1 s，密度数值保持不变。位置、速度和重力按该单位系转换，导出时恢复 SI，质量单位为 0.05³ kg。standard 档原生粒距 0.005，与示例相同。采用 IR 的时钟和零重力。γ=2000 来自示例，γ=6 取自论文图 13 的量级，仅取该张力数值，其他参数仍与本测试的 γ=2000 臂相同。γ=0 作为关闭对照。两种强度的[温和参数](../../plugins/peridyno/profiles/cube_gamma6.json)和[高强度参数](../../plugins/peridyno/profiles/cube_gamma2000.json)均原样存入每次运行的 `native_raw/parameter_mapping.json`。

**两组 γ 均未标定到 0.072 N/m。** λ、μ 和 κ 与 IR 的运动黏度、体积模量也没有完成物理换算。参数文件中的 `reference_*` 仅限制允许配对的 SI 工况，未声明的高黏度或高张力臂会报错。几何和时钟可直接对齐，材料响应仍需独立振荡周期、衰减和压缩度标定。此轮用于方法复现和参数敏感性分析，尚不能据此宣称同材料误差、稳定性或性能优劣。

## 全窗观测

球度取粒子中心三维凸包的 `(36πV²)^(1/3)/A`，初值 0.8060。密度峰值取各求解器在 0 < t ≤ 36 ms 外层端点的最大粒子密度比。两边的密度核和自由面处理不同，这一列主要用于方法内部诊断。主求解器初帧未输出密度。PeriDyno 的压力、维里应力和 SI 表面能均列 N/A。

| 求解器 | 粒子数 | 张力输入 | 36 ms 球度 | 峰值 ρ/ρ₀ | 墙钟 s |
|---|---:|---:|---:|---:|---:|
| sphipc_cuda | 1,000 | 0 N/m | 0.8060 | 1.0000 | 3.05 |
| sphipc_cuda | 1,000 | 0.072 N/m | 0.9972 | 1.0146 | 16.11 |
| PeriDyno | 1,000 | 0 | 0.8069 | 1.0000 | 2.30 |
| PeriDyno | 1,000 | 6 | 0.9773 | 1.0098 | 1.64 |
| PeriDyno | 1,000 | 2000 | 0.9978 | 1.6729 | 2.26 |
| sphipc_cuda | 4,096 | 0 N/m | 0.8060 | 1.0000 | 11.98 |
| sphipc_cuda | 4,096 | 0.072 N/m | 0.9987 | 1.0221 | 58.80 |
| PeriDyno | 4,096 | 0 | 0.8148 | 1.0000 | 4.55 |
| PeriDyno | 4,096 | 6 | 0.8901 | 1.0026 | 4.47 |
| PeriDyno | 4,096 | 2000 | 0.9990 | 1.1826 | 4.88 |

加密后两种方法的开张力臂都比关张力臂更圆。主求解器开张力臂的末帧球度从 0.9972 升至 0.9987。PeriDyno 两档均维持 2000 > 6 > 0 的末帧球度排序，但 γ=6 的末值下降 0.0872，且关张力时加密档仍有轻微漂移。γ=2000 的末帧球度与主求解器都接近 1，其粗档峰值密度却达到 1.67ρ₀。无法把球度接近当成应力或材料等价的证据。加密时粒距与步长同时变化，尚缺单独时间步收敛检查。

![两档粒数的 PeriDyno 球度与峰密度](baseline_peridyno_liu26/peridyno_sensitivity.png)

![同一中心剖面下的四条 base 轨迹，PeriDyno 开启臂采用 γ=6](baseline_peridyno_liu26/comparison_keyframes.png)

[加密档的同窗中心剖面](baseline_peridyno_liu26/standard_comparison_keyframes.png)同样采用 γ=6。图板按物理时间插值，统计仅用实际外层端点。

10 条轨迹的活动质量相对漂移均为 0。主求解器四条轨迹在 `a2290ee9b5896357a0bcf65e3392b7170ec52642` 上完成独立回放及质量审计，base 各 144 个接受段，standard 各 288 个接受段，均为 0 次二分拒步。纯液体没有固体几何，CCD 与四面体翻转均记 N/A。计时包含求解子进程的原生读写，排除公共测量和渲染。本机 RTX 4090 同期有其他任务，墙钟仅供估算复跑开销。PeriDyno 峰值显存未采集，进程内存见索引。此前一次套件在其他插件更新入口时中止，未混入统计。

两支同步视频均保留在本机，路径分别为 `runs/peridyno/gamma6/g1_cube_to_sphere/20261212T022525Z_c533c720/compare/comparison_side_by_side.mp4` 和 `runs/peridyno/paired/g1_cube_to_sphere/20261212T023027Z_079bae2a/compare/comparison_side_by_side.mp4`。

## 复跑

在基准仓根目录、CUDA 开发命令行中执行。实测为 Windows、CUDA 12.2.140、MSVC 14.44、sm_89，使用了 `--allow-newer-msvc` 兼容开关，匹配工具链时可省略。构建生成 `build.json`，记录原命令与驱动、上游核、可执行文件的 SHA-256。已有干净克隆时可跳过前两行。插件可装进独立目录，保持主环境依赖不变。

```powershell
git -c core.autocrlf=false clone --no-checkout https://github.com/peridyno/peridyno.git ../baselines/peridyno
git -C ../baselines/peridyno checkout --detach f4397b9c02a9941649c8bde0063f6abd294e82bd
.venv/Scripts/python.exe plugins/peridyno/native/build.py ../baselines/peridyno ../baselines/peridyno-build --arch sm_89 --allow-newer-msvc
.venv/Scripts/python.exe -m pip install --no-deps --no-build-isolation --target ../baselines/peridyno-python ./plugins/peridyno
$env:PYTHONPATH = (Resolve-Path ../baselines/peridyno-python).Path
$env:SPHBENCH_PERIDYNO_BIN = (Resolve-Path ../baselines/peridyno-build/liu26.exe).Path
$env:SPHBENCH_PERIDYNO_PROFILE = (Resolve-Path plugins/peridyno/profiles/cube_gamma6.json).Path
$bench = '.venv/Scripts/bench.exe'
& $bench solvers check peridyno_liu26
.venv/Scripts/python.exe -m pytest -q tests/test_peridyno.py
& $bench suite verify g1_cube_to_sphere --arms standard no_surface_tension --solvers sphipc_cuda peridyno_liu26 --runs-root runs/peridyno/verify
$batch = & $bench suite run g1_cube_to_sphere --arms standard no_surface_tension --solvers sphipc_cuda peridyno_liu26 --runs-root runs/peridyno/gamma6 --timeout-s 90
$paired = & $bench suite verify g1_cube_to_sphere --resolution standard --arms standard no_surface_tension --solvers sphipc_cuda peridyno_liu26 --runs-root runs/peridyno/paired
$runs = foreach ($arm in 'standard','no_surface_tension') {
  foreach ($solver in 'sphipc_cuda','peridyno_liu26') {
    & $bench run g1_cube_to_sphere --solver $solver --arm $arm --resolution standard --no-preview --runs-root runs/peridyno/paired
  }
}
& $bench compare $paired --runs @runs
$env:SPHBENCH_PERIDYNO_PROFILE = (Resolve-Path plugins/peridyno/profiles/cube_gamma2000.json).Path
$high = & $bench run g1_cube_to_sphere --solver peridyno_liu26 --runs-root runs/peridyno/gamma2000
$fineHigh = & $bench run g1_cube_to_sphere --solver peridyno_liu26 --resolution standard --no-preview --runs-root runs/peridyno/refined2000
.venv/Scripts/python.exe scripts/peridyno/summarize.py $batch $paired $high $fineHigh --out runs/peridyno/summary
```

也可在 `local_paths.json` 配置 `peridyno_bin`、`peridyno_profile`，环境变量优先。新算例可以将参数文件内容直接置于 `external_baselines.peridyno.peridyno_liu26`，显式 IR 声明优先于机器侧参数文件。插件测试在指向 CUDA 可执行程序时通过 5 项，无运行时时通过 4 项并跳过 1 项硬件测试。
