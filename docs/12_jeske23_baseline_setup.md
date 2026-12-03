# Jeske 2023 外部基线与同窗验证

## 论文复现场景

Jeske、Westhofen、Löschner、Fernández-Fernández 与 Bender 的论文发表于 ACM TOG，后在 SIGGRAPH 2024 展示。这里采用官方 Replicability 页指定的三个 JSON。下表的长度、时间、速度均为上游场景数值。三个场景初态液体均为空，沿 +Y 向上，求解器均为三维 DFSPH（`simulationMethod=4`），固定边界使用 Bender 2019 体积图（`boundaryHandlingMethod=2`）。[论文与 DOI](https://doi.org/10.1145/3631936) · [复现场景目录](https://splishsplash.readthedocs.io/en/latest/replicability.html) · [逐文件哈希与许可证](../cases/external_refs/jeske23/PROVENANCE.md)

| 原始输入 | Covered Sphere，图 8 左 | Fluid Chain，图 10 | Water Bell，图 9 |
|---|---|---|---|
| 几何 | 单股向下，球心 (0,1.9080313,0)，R=0.4545640，球顶距喷口 0.55613，外有倒置盒壁 | 两口在 (±0.5,0,0)，沿 (∓1,−1,0)/√2，夹角 90°，轴线交于 (0,−0.5,0) | 同轴上、下两口，Y=2.9187260 / 2.0171607，间隔 0.9015653，沿 −Y / +Y，自由对撞 |
| 发射 | (0,2.9187260,0)，速度 1，0–100 | 各 4，0–100,000 | 各 5，0–100 |
| 粒子半径；整数口宽；真实喷射半径 | 0.025；6；0.15 | 0.01；17；0.17 | 0.015；16；0.24 |
| 发射层与理想通量 | 32 粒/层，约 640 粒/s | 225 粒/口/层，合计 90,000 粒/s | 208 粒/口/层，合计约 69,333 粒/s |
| 粒子峰值估算与分配上限 | 无回收，全发射期约 6.40 万，上限 100 万 | 有回收，上限 1,000 万。按发射口到 Y=−10 的自由飞行约 1.17 s，域内量级约 10.5 万；碰撞、收缩和复用滞后会改变峰值 | 无回收，全发射期约 693 万，上限 1,000 万 |
| 总时窗与交互暂停 | `stopAt=-1`，`pauseAt=20` | `stopAt=-1`，`pauseAt=-1` | `stopAt=-1`，`pauseAt=20` |
| 压力/散度误差设置 | 0.01 / 0.1 | 0.05 / 0.01 | 0.05 / 0.1 |
| 固定步长与 CFL 备用值 | Δt≈0.001，关闭 CFL，系数 0.9，范围 [1e−5,0.01] | Δt=0.001，关闭 CFL，系数 0.5，范围 [1e−4,0.005] | 同包球 |
| JSON 核 / 梯度核 | 0 / 0，三次样条 | 4 / 4，预计算三次样条 | 0 / 0 |

三个 JSON 均开启散度求解、Z 排序和初始暂停。压力最少迭代 2 次，压力与散度最多各 100 次。重力 Y≈−9.81，包球和水钟的 Z 分量约 4.29×10⁻⁷。液体密度 1,000，独立黏性方法为 0。原始发射量按完整离散圆盘和层间距 2r 估算，端点至多相差一个发射周期。链例的回收设置读取向量 `emitterBoxMin/Max`（各轴 ±10），同一文件还保存了 `emitterBoxMin1=-3` 等旧标量字段。全发射期的累计通量约 90 亿粒次，其中含复用。[上游场景读取](https://github.com/InteractiveComputerGraphics/SPlisHSPlasH/blob/043c373094728d599f4b3999a043fe6520bae662/SPlisHSPlasH/Utilities/SceneParameterObjects.cpp) · [复用实现](https://github.com/InteractiveComputerGraphics/SPlisHSPlasH/blob/043c373094728d599f4b3999a043fe6520bae662/SPlisHSPlasH/EmitterSystem.cpp)

| 原 JSON 的 Jeske 参数 | 包球 | 流体链 | 水钟 |
|---|---:|---:|---:|
| `surfaceTensionMethod` | 4 | 4 | 4 |
| `surfaceTension` | 125.00000559 | 9000 | 8799.9992758 |
| `surfaceTensionBoundary` | 1500.0000671 | 0 | 0 |
| `surfaceTensionViscosity` | 0.200000003 | 0.0075 | 0.05 |
| `surfaceTensionViscosityBoundary` | 0 | 0 | 0 |
| `surfaceTensionMaxIter` | 100 | 100 | 100 |
| `surfaceTensionMaxError` | 0.001 | 0.0001 | 0.001 |
| 旧字段 `surfaceTensionMode` | 1 | 缺省 | 1 |

3.0.0 的 Jeske 实现注册了 `surfaceTensionXSPH`（默认 0）与只读迭代计数，未注册 `surfaceTensionMode`。适配运行读取 C++ 参数对象核对实际材料。该 wheel 初始化 DFSPH 后三例实际核/梯度核均报告 4/4，包球与水钟的 JSON 请求和实测值分别保留在 `scene.json`、`effective.json`。[Jeske 实现](https://github.com/InteractiveComputerGraphics/SPlisHSPlasH/blob/043c373094728d599f4b3999a043fe6520bae662/SPlisHSPlasH/SurfaceTension/SurfaceTension_Jeske2023.cpp)

**网格和口径。** 圆口沿旋转矩阵的第一列喷射。包球与水钟上口绕 −Z 转约 π/2，水钟下口绕 +Z 转约 π/2。链例左口绕 −Z 转 π/4，右口绕 +Z 转 −3π/4。读取器将 6.2575、16.6667 和 17 读为无符号整数。离散盘半径为 `width × particleRadius`，粒子横向间距为 2r，圆盘格点截于该半径。包球和水钟 JSON 中发射器的包围盒半宽分别为 0.312875 和 0.5，与实际发射半径有明显差异。[圆口格点和变换实现](https://github.com/InteractiveComputerGraphics/SPlisHSPlasH/blob/043c373094728d599f4b3999a043fe6520bae662/SPlisHSPlasH/Emitter.cpp)

| 源仓真实路径 | Git blob 大小与网格 | 场景变换及边界 |
|---|---|---|
| `data/models/sphere.obj` | 59,988 B，382 顶点、760 三角形，局部各轴 [−1,1] | 等比 0.4545640，平移 (0,1.9080313,0)，零旋转。实际 Y=[1.4534673,2.3625953] |
| `data/models/UnitBox.obj` | 784 B，8 顶点、12 三角形，局部各轴 [−0.5,0.5] | 边长 5.3896017，中心 (0,2,0)，零旋转，`mapInvert=true`。实际 X/Z=±2.694801，Y=[−0.694801,4.694801]。JSON 保存的显示包围盒 X/Z=±5.389602，Y=[−0.559299,10.219904] |
| `data/emitter_boundary/EmitterCylinder.obj` | 37,677 B，324 顶点、640 三角形；局部沿 X，内孔半径 0.5，开口 X=0.5，背部最远 X=−0.6 | 模拟器为每支圆口自动生成。对 Bender 边界，轴向缩放 2.25h（h=4r），横向缩放 2.25(a+2r)，其中 a 为离散盘半径。轴角与平移均取对应发射器 |

球和盒均为固定刚体，体积图 20³，厚度 0，采样模式 0。链和水钟的显式 `RigidBodies` 均为空。渲染、暂停、旧导出设置及原始精度可在三份参考文件逐项检查。[固定网格模型](https://github.com/InteractiveComputerGraphics/SPlisHSPlasH/tree/043c373094728d599f4b3999a043fe6520bae662/data/models) · [发射边界装配](https://github.com/InteractiveComputerGraphics/SPlisHSPlasH/blob/043c373094728d599f4b3999a043fe6520bae662/Simulator/SimulatorBase.cpp)

## 双边参数与相似尺度

| SPlisHSPlasH 的实际输入 | sphipc_cuda 的实际输入 |
|---|---|
| Jeske 读取上表经验系数。包球强黏附保留论文的 1500/125，弱黏附只将边界系数置零。链与水钟沿用原材料。 | 三例均用 γ=0.072 N/m、ρ₀=1,000 kg/m³、ν=1×10⁻⁶ m²/s、gᵧ=−9.81 m/s²。球体强/弱黏附取 θ=30°/130°，喷口 90°。 |
| Akinci 采用方法 2 和独立参数块。链对照使用上游构造默认值 0.05 / 0.01，独立黏性方法为 0。 | 链在相同 SI 几何和水材料上仅算一次，同一条 CUDA 轨迹供两个外部模型对照。 |
| 输入和输出经相似变换。设 L 为每个上游长度单位对应的米数，物理时间倍率 T=√L，速度倍率 L/T。包球 L=0.04，链和水钟 L=0.0225。 | 直接使用 SI 输入。射流直径/靶半径、喷口间距/口径、对撞角和入口 Froude 数随映射保持。以入口直径为尺度的 SI Weber 数依次为包球 6.67、链 38.25、水钟 84.38。外部经验系数缺少等效 γ 的独立压差标定。 |
| DFSPH、体积图、原生受驱动的近口区域、超出 AABB 后进入复用队列。每次原生子步跟踪发射层，区分原生 id、发射来源、出生代次，输出域内占用。域外粒子在再次发射前仍由上游管理。 | IPC 三角面与湿接触，出生按本地外层事件，越出 AABB 即退出。两边使用同一包的世界空间壁面三角形、同一盘面口径和格点通量。包球远场盒替换为开放流出域以观察尾流。 |
| 无界面 FP32 wheel，固定子步最大为上游 0.001。每一 SI 外层端点核对原生时钟，读实际质量、位置、速度与密度。新生当步的陈旧密度标为缺测。 | CUDA FP64 原生接受段，牛顿求解可二分，外层时钟由算例规定。独立段级审计和事件质量账本由本机程序提供。 |
| `native_raw/scene.json`、共用壁面 OBJ、`driver.json`、`effective.json`、原始粒子帧和上下游日志均随 run 保存。强弱参数为定性工况，静滴读数另列。 | `native_raw/advance/physics.ini`、`emitters.txt`、`outflows.txt` 记录生效 SI 输入。相同 `case_bundle` 归档到各个 run 并核验材料、液体与固体哈希。 |

球心移至原点。喷口平面 Y=40.428 mm，球半径 18.183 mm，喷口半径 6 mm，速度 0.2 m/s。链口在 X=±11.25 mm、Y=0，半径 3.825 mm，各 0.6 m/s，考虑重力的名义交汇面 Y=−14.70 mm，盒底 Y=−96 mm。水钟出口 Y=±10.143 mm，半径 5.4 mm，各 0.75 m/s，盒底 Y=−48 mm。球的排水下界为 −85 mm。每支喷口使用有背盖的 40 边形筒，形状取自上游内径和长度。外部 worker 在边界初始化前移除上游附加的喷口壳，保留 IR 显式壁面与上游入口速度驱动。

| 算例 | base / standard / fine 粒距（mm） | 各档不可变液体槽数 | 外层 Δt（ms） | 对比窗 |
|---|---|---|---|---|
| 包球 | 1.714 / 0.800 / 0.632 | 2,627 / 26,727 / 55,963 | 4 / 1.5 / 1 | 600 ms |
| 流体链 | 0.850 / 0.588 / 0.450 | 13,386 / 38,086 / 81,450 | 1.35 / 0.9 / 0.675 | 135 ms |
| 水钟 | 1.200 / 0.831 / 0.635 | 10,626 / 30,140 / 64,350 | 1.2 / 0.8 / 0.6 | 120 ms |

上游粒距乘 L 后依次为 2.000、0.450、0.675 mm。包球 base 采用 7 粒宽的盘，原文为 6 粒宽。一次 11 粒宽、三级细分球的 CUDA 试跑耗时约 13 分钟到达 156 ms；同设置的 Jeske 至 440 ms 仍在球底聚液。7 粒宽、二级细分球的 Jeske 探索窗延至 1.2 s，约 480 ms 后出现连续尾流，故把共同窗定为 600 ms。链和水钟的 base 均为 9 粒宽，standard 为 13 粒宽。槽数是容量，实际域内峰值由轨迹统计。

## 安装与复现

本机 benchmark 使用 Python 3.12.10。PyPI 提供 `pysplishsplash-3.0.0-cp312-cp312-win_amd64.whl`，wheel SHA-256 为 `8aaee22b6ada6c722efa64ef0ef07f24fa3f25b0805a3df31cc8da33801dfee0`。模拟器日志报告构建提交 `f688c798d3d4d900bb2cea6de7605547fe23d506`。与场景固定标签相比，三个 JSON、发射逻辑、Jeske/Akinci 代码、SimulatorBase 均逐文件相同。wheel 使用 CompactNSearch 与 OpenMP。[PyPI 发行包](https://pypi.org/project/pysplishsplash/3.0.0/) · [构建提交与标签的差异](https://github.com/InteractiveComputerGraphics/SPlisHSPlasH/compare/f688c798d3d4d900bb2cea6de7605547fe23d506...043c373094728d599f4b3999a043fe6520bae662)

在 benchmark 仓根的 PowerShell 中运行。可从已配置的 Python 3.12 执行 `-m venv`。只运行基准仓原有命令时，安装核心包即可。

```powershell
python -m venv ..\baselines\splash-env
..\baselines\splash-env\Scripts\python.exe -m pip install --only-binary=:all: pysplishsplash==3.0.0 numpy==1.26.4
.\.venv\Scripts\python.exe -m pip install -e . -e .\plugins\splishsplash
$env:SPHBENCH_SPLISHSPLASH_PYTHON = (Resolve-Path ..\baselines\splash-env\Scripts\python.exe).Path
$env:OMP_NUM_THREADS = '4'
$bench = '.\.venv\Scripts\bench.exe'
& $bench solvers check jeske23
& $bench solvers check akinci13
& $bench suite run jeske_covered_sphere --arms wet --solvers jeske23 --window-s .008 --timeout-s 120
& $bench suite run jeske_covered_sphere --timeout-s 1500
& $bench suite run jeske_fluid_chain --solvers jeske23 sphipc_cuda akinci13 --timeout-s 1500
& $bench suite run jeske_water_bell --timeout-s 1500
& $bench suite run jeske_sessile_calibration --timeout-s 300
```

也可在忽略入库的 `local_paths.json` 写入 `{"splishsplash_python":"../baselines/splash-env/Scripts/python.exe"}`，环境变量优先。参考源码可用 `git clone --branch 3.0.0 --depth 1 https://github.com/InteractiveComputerGraphics/SPlisHSPlasH.git ../baselines/SPlisHSPlasH` 获取。三份原始 JSON 随基准仓安装，常规运行无需源码检出。

套件自动执行 compare；独立执行的 run 可用下列命令重组。验证会逐项核对不可变输入、完整物理窗、求解器指纹与各臂集合。图板同步共用首视角，视频按算例包含截面或正交/斜视。外部纯流体的连续 CCD、四面体翻转、原生 GPU 显存显示为 N/A。

```powershell
$verified = & $bench suite verify jeske_fluid_chain --solvers jeske23 sphipc_cuda akinci13
# $jeske、$cuda、$akinci 为各自 bench run 返回的绝对目录
& $bench measure $jeske
& $bench preview $jeske
& $bench compare $verified --runs $jeske $cuda $akinci
```
