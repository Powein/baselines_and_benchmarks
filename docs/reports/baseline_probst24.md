# Probst 与 Teschner 2024 · 单相液体压力与表面张力联合求解

**在相同的 4 mm 自由液方块上，SPHandIPC 两档均在 1.50 ms 首次达到 0.95 球度，Probst 子集需要 3.25 和 3.375 ms。** 四条零张力对照全程静止。对 Probst 子集的独立球滴压力检查显示，在固定粒子数、改变粒距时，末段平均压力比 Young–Laplace 预测低 3.3% 至 6.5%。两种求解器采用不同的有效表面面积和压力模型，以上时间差不能单独归因于求解算法，也没有外部真值判定哪条松弛轨迹更准确。

[两档输入指纹、求解器版本与十条轨迹索引](baseline_probst24/index.json) · [逐帧测量](baseline_probst24/curves.csv) · [base 配对表](baseline_probst24/base_comparison_table.csv) · [standard 配对表](baseline_probst24/standard_comparison_table.csv) · [压力检查表](baseline_probst24/laplace.csv) · [可选插件](../../plugins/probst)

## 文献与复现范围

依据 Timo Probst 和 Matthias Teschner 的 [Unified Pressure, Surface Tension and Friction for SPH Fluids](https://doi.org/10.1145/3708034)，ACM TOG 44(1), Article 7，2024 年 12 月发表，后在 [SIGGRAPH 2025](https://s2025.conference-schedule.org/presentation/?id=paperstog_110&sess=sess136) 展示。核对了[作者主页](https://timo-probst.github.io/)和[作者版 v3 论文](https://cg.informatik.uni-freiburg.de/publications/2024_TOG_unifiedPressureSurfaceTensionFriction_v3.pdf)，未找到对应的作者公开求解器。所据 PDF 的 SHA-256 为 `22493499152b364611c8eddbcd8b3b398e9fab843513c512c409294c25b21e3b`。

`probst24_free` 为[独立 C++17 实现](../../plugins/probst/native/probst.cpp)，覆盖论文算法 1 的三维单相自由液体分支。此时固壁摩擦项为零。采用投影松弛 Jacobi，无附录 B 的 NNCG 加速。支持均匀等质量、全部激活、无边界的单阶段液体。固壁、润湿、多相、接触摩擦、软体耦合、发射和流出均不在复现范围。不得据此评价论文完整接触模型、作者的 GPU 性能或本项目的防穿透能力。

## 离散与 SI 映射

[适配器](../../plugins/probst/sphbench_probst/__init__.py)读取原始 SI 粒子坐标、速度、粒距 `h = diameter`、密度 ρ₀、运动黏度 ν、液气张力 γ、竖向重力及外层时间步。要求质量与 `m = ρ₀ h³` 一致。每条运行的 `native_raw/parameter_mapping.json` 保存原物理参数和实际驱动配置。FP64 粒子索引固定，无单位缩放或按结果拟合。

- 记 $V=h^3$，$g^a_{ij}=V\nabla_i W_a(x_i-x_j)$。压力和表面张力均采用三维 Monaghan 三次样条，支撑半径分别为 $2h$、$3h$。求和含自项。按论文第 5.1–5.2 节取 $\epsilon=0.05$、$A_0=\pi h^2/4$。
- 重力与黏性在联合迭代之前计算。按论文第 6.1 节选用 Weiler 等 2018 的黏性模型，核对了 [SPlisHSPlasH 的流体离散](https://github.com/InteractiveComputerGraphics/SPlisHSPlasH/blob/043c373094728d599f4b3999a043fe6520bae662/SPlisHSPlasH/Viscosity/Viscosity_Weiler2018.cpp)。以当前求和密度 $\rho_i=\rho_0 V\sum_j W_p$、$\mu=\rho_0\nu$ 解 $(I-\Delta t L)u=v^n+\Delta t\,g$，CG 相对残差阈值 $10^{-9}$，最多 256 次。$L_i=(10\mu/\rho_i)\sum_j(m/\rho_j)[(u_i-u_j)\cdot x_{ij}]/(\|x_{ij}\|^2+0.01(2h)^2)\nabla_i W_p$。这里只复现流体项。
- 每个时间步从 $p=0,F=0$ 开始。按式 (4)、(20) 更新预测速度 $v_i=u_i+\Delta t[F_i/m-\sum_j(p_i+p_j)g^p_{ij}/\rho_0]$。式 (21) 的线性化体积余量为 $e_i=1-\rho_i/\rho_0-\Delta t\sum_j(v_i-v_j)\cdot g^p_{ij}$。按式 (30–32)，$D_i=\partial e_i/\partial p_i=\Delta t^2(\|\sum_j g^p_{ij}\|^2+\sum_j\|g^p_{ij}\|^2)/\rho_0$。更新 $p_i\gets\max(0,p_i-0.5e_i/D_i)$，孤粒子对角为零时保留零压。
- 按式 (22–25) 在预测位置 $y=x+\Delta t\,v$ **重新求值** $C_i=1-V\sum_j W_s(y_i-y_j)$，$S_i=\max(C_i,0)/\sqrt{C_i^2+\epsilon^2}$。力目标 $T_i=\gamma A_0\sum_j(S_i+S_j)g^s_{ij}$ 仍用步初核梯度。与压力同步更新 $F\gets F+0.5\alpha(T-F)$。步初按 $4h$ 建候选表，每轮检查相对平均预测平移的最大位移小于 $h/2$。超界即报错，防止漏掉进入支撑域的邻居。
- 采用式 (34) 的全局最小步长。对 $F-T(F)$ 直接求导，按式 (37) 在步初取 $S'_i$，得到 $\alpha^{-1}=1+\Delta t^2\gamma A_0\max_i(S'_i\|\sum_jg^s_{ij}\|^2+\sum_j S'_j\|g^s_{ij}\|^2)/(3m)$。v3 式 (35) 展开式的加号与代入式 (22) 的负梯度符号存在歧义。这里以式 (34b) 定义为准，并用有限差分验证残差的对角块迹。
- 保留式 (27) 的平均压缩量与力残差之和 ≤ 0.001。由于前者无量纲，后者以 N 计，毫米算例中单用此条件可能让零力初值直接过关。再要求粒子平均 $|\min(e_i,p_iD_i)|\le10^{-4}$，且平均 $\|F_i-T_i\|/(\gamma h)\le10^{-3}$，零张力时后项为零。最多 500 次 Jacobi 更新，超限即失败。用满足条件的同一轮速度推进并重算端点密度。

**与当前方法的联系。** 两者都在 $3h$ 支撑上使用液气数密度亏缺和 0.05 平滑。当前 `sphipc_cuda` 还用静态格点核和归一化，液气能量系数为 `γ × 4.67 × V/h`，同时包含体积与排斥项。Probst 子集使用论文给定 $A_0$ 和非负压力投影，没有套用 IR 中的面积系数、体积模量、排斥模量、Newton 或 CCD 参数。此处可对照同一标称 γ 下的可观测运动。压力乘子、维里应力和 EOS 各有定义，公共探针对该子集的后两类量及主方法专属能量均记 N/A。`frames.bin` 逐外帧顺序为位置、速度、密度、压力四段小端 FP64，首帧的压力零值只表示尚未求解。

## 同输入对照

使用已登记的 [g1_cube_to_sphere](../../cases/g1_adhesion_cohesion/g1_cube_to_sphere.py)。零初速、零重力、ρ₀ = 1000 kg/m³、ν = 10⁻⁶ m²/s、质量 64 mg。基准臂 γ = 0.072 N/m，关闭臂唯一变化为 γ = 0。base 为 1000 粒子、0.4 mm、0.25 ms × 144，standard 为 4096 粒子、0.25 mm、0.125 ms × 288。每档同一臂的两个求解器先校验完整 IR 指纹，再以公共时钟测量。额外两条减半步长轨迹仅将 Probst 内部步数改为 2，保持原 IR 及原观察帧。

球度采用粒子中心凸包的 $(36\pi V_{\rm hull}^2)^{1/3}/A_{\rm hull}$，初始为 0.8060。下表均为开启张力臂。首达时间取实际观测帧，未对阈值穿越插值，峰速按全部公共观测帧统计。

| 粒子数 | 方法 | 首达 0.95 球度 (ms) | 36 ms 球度 | 峰速 (m/s) |
|---:|---|---:|---:|---:|
| 1000 | SPHandIPC CUDA | 1.500 | 0.99725 | 0.5387 |
| 1000 | Probst 子集 | 3.250 | 0.97810 | 0.2504 |
| 1000 | Probst 子集，半步 | 3.250 | 0.96481 | 0.2616 |
| 4096 | SPHandIPC CUDA | 1.500 | 0.99872 | 0.6884 |
| 4096 | Probst 子集 | 3.375 | 0.98743 | 0.3151 |
| 4096 | Probst 子集，半步 | 3.375 | 0.99281 | 0.3360 |

![两档立方体松弛的球度与峰速](baseline_probst24/cube.png)

[base 同窗剖面](baseline_probst24/base_comparison_keyframes.png) · [standard 同窗剖面](baseline_probst24/standard_comparison_keyframes.png)

关闭张力的四条轨迹在 36 ms 内峰速均为零，终态球度维持 0.8060。十条轨迹活动质量相对漂移均为零。主方法复用同输入的四条不可变轨迹，版本 `a2290ee9b5896357a0bcf65e3392b7170ec52642`，已过独立回放与质量审计。纯流体无固体 CCD 或单元翻转指标。Probst 子集不提供原生几何审计。CPU 与 GPU 同机另有实验，索引中的运行耗时只用于预估成本。

Probst 子集在两档原步长上的每步 Jacobi 平均次数为 26.01、25.26，最大 48、32。最大端点 $\rho/\rho_0$ 为 1.0110、1.0119，步长减半后降为 1.0032、1.0033。四条有张力的 Probst 轨迹总动量模长均低于 $3\times10^{-21}$ kg·m/s。原步长末帧的全粒子平均压力为 64.72、72.98 Pa。此时液滴仍在振荡，不能将末帧压力视为静态标定。步长减半保持了观测到的首达时刻，末帧球度分别改变 −0.01329、+0.00538。两种分辨率同时改变粒距和步长，当前证据不足以给出空间收敛阶。

## 球滴压力独立检查

[独立驱动](../../scripts/probst/laplace.py)按论文图 14 和式 (29) 的思路做两组变化。初始取以格点为中心、欧氏半径分别为 3、5、7 个格距的整数格点球，使用完整粒子体积，等效半径 $R=(3Nh^3/4\pi)^{1/3}$。沿用上述水参数及零重力，步长 $0.2\sqrt{\rho_0h^3/\gamma}$，每例 300 步。先取每步所有粒子的压力乘子算术平均，再统计最后 60 步。误差线表示这 60 个均值的时间标准差。三例固定 h，三例固定 N，中点共用。该驱动独立于受控方块套件，未调整论文的面积参数。

![Young–Laplace 曲线与三组粒子压力实验](baseline_probst24/laplace.png)

| N | h (μm) | 等效 R (mm) | $2\gamma/R$ (Pa) | 末段压力均值 ± 标准差 (Pa) | 相对偏差 |
|---:|---:|---:|---:|---:|---:|
| 123 | 250 | 0.771 | 186.70 | 130.83 ± 1.37 | −29.92% |
| 515 | 250 | 1.243 | 115.84 | 108.33 ± 2.58 | −6.48% |
| 1419 | 250 | 1.743 | 82.63 | 91.99 ± 0.52 | +11.33% |
| 515 | 150 | 0.746 | 193.06 | 186.44 ± 3.18 | −3.43% |
| 515 | 400 | 1.989 | 72.40 | 69.99 ± 0.55 | −3.33% |

中点额外将两项分离容差收紧十倍，测得 107.94 ± 1.64 Pa，相对偏差 −6.82%。压力随半径增大而降低，固定粒距下的绝对误差仍明显。

**[固定物理半径加密](baseline_probst24/fixed_radius.csv)** 单独控制了时间步与时长。按粒子数反算粒距以保持等效 R = 1.25 mm，理论压力 115.20 Pa。三例均为 62.5 μs × 576 步，共 36 ms，取末 116 步统计。

| N | h (μm) | 末段压力均值 ± 标准差 (Pa) | 相对偏差 |
|---:|---:|---:|---:|
| 123 | 405.17 | 81.03 ± 4.40 | −29.66% |
| 515 | 251.38 | 103.63 ± 0.92 | −10.05% |
| 1419 | 179.31 | 118.41 ± 2.20 | +2.79% |

固定半径组随加密绝对偏差下降，最细档的偏差变为正值。全部九条球滴轨迹的末段均方根速度约在 0.015 至 0.048 m/s 之间，不能假定已完全静止。这组小球验证了压力量级与半径趋势，尚未重现论文图 14 的全部精度。若用作定量标定，仍需检查长时间衰减及边界格点采样敏感性。

## 构建与重放

在基准仓根目录已安装 bench 的环境中执行。仅本插件需要带 OpenMP 的 C++17 编译器，本次用 GCC 16.2。默认输出 `../baselines/probst-build/probst24_free[.exe]`，`SPHBENCH_PROBST_BIN` 可指定程序，旁边须保留 `probst24_free.build.json`。插件核验可执行文件和可见源码的哈希。`SPHBENCH_PROBST_THREADS` 默认 6，`SPHBENCH_PROBST_SUBSTEPS` 默认 1。以下从头生成两档套件和独立诊断，主方法需要已配置的 CUDA 求解器。`laplace.py` 要求输出目录尚不存在。

```powershell
$py = '.venv/Scripts/python.exe'
$bench = '.venv/Scripts/bench.exe'
& $py plugins/probst/native/build.py ../baselines/probst-build --cxx ../sphandipc/.tools/w64devkit/bin/g++.exe
& $py -m pip install --no-deps --no-build-isolation -e ./plugins/probst
& $bench solvers check probst24_free
& $py -m pytest -q tests/test_probst.py

$root = 'runs/probst/replay-' + (Get-Date -Format 'yyyyMMdd-HHmmss')
$env:SPHBENCH_PROBST_SUBSTEPS = '1'
$batches = foreach ($level in 'base','standard') {
  & $bench suite run g1_cube_to_sphere --resolution $level --arms standard no_surface_tension --solvers sphipc_cuda probst24_free --runs-root $root --timeout-s 300
}
$env:SPHBENCH_PROBST_SUBSTEPS = '2'
$half = foreach ($level in 'base','standard') {
  & $bench run g1_cube_to_sphere --solver probst24_free --resolution $level --arm standard --no-preview --runs-root $root --timeout-s 300
}
$env:SPHBENCH_PROBST_SUBSTEPS = '1'
& $py scripts/probst/laplace.py "$root/laplace"
& $py scripts/probst/laplace.py "$root/fixed" --fixed-radius
& $py scripts/probst/summarize.py @batches @half --sweep "$root/laplace" --fixed "$root/fixed" --out "$root/summary"
```

本次实际使用 `suite verify` 生成两档受控输入，`bench compare <batch> --runs <四条轨迹目录>` 复用先前 CUDA 结果，未重写原件。两段 `comparison_side_by_side.mp4` 均已解码计数，各 120 帧、5 秒，批次号见索引。若要只验收 CPU 子集，可运行上面的构建、测试、`bench run` 和独立压力步骤。

[测试](../../tests/test_probst.py)在本机构建后通过 8 项。覆盖输入不变性、拒绝壁面、时间步与帧完整性、表面能负梯度与残差迹有限差分、总力与力矩、压力单位响应、稠密隐式黏性参考解、单步非负压力互补与预测位置反算、开关张力各两外帧集成测试。未构建二进制时跳过 4 项需要求解器的测试。
