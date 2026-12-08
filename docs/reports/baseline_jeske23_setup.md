# Jeske 2023 外部基线与同窗验证

## 实测结果

三个射流算例从空域连续发射，并与一套静滴标定共同形成 12 条完整对比轨迹、4 支同步视频。另有 5 条 Jeske 分辨率或深域补跑。下面的末段统计只取完整物理窗的最后 20%，在各方法共有的均匀外层时钟上计算，CUDA 的二分子步在段级审计中保留。源轨迹、输入指纹、视频解码记录和各指标的有效帧数可逐项复查。[运行索引](jeske23_results/run_index.json) · [末段统计 CSV](jeske23_results/windows.csv)

### 包球与球底尾流

共同观察窗为 600 ms。为区分球底聚液和真正的下流，沿球面从 15° 至 165° 分成五带，每带 16 个方位扇区，统计距理想球面不超过 2Δx 的粒子。球底以下 0–0.6R 的轴向小带，每带至少两个粒子且距中心线不超过 0.45R，才计入尾流占用。再以 1.65Δx 的三维邻域检查上半球壳与球底以下超过 0.6R 的液体是否连通。

| 方法与工况 | 五带中覆盖最少一带的方位覆盖中位数 | 轴向各带均有尾流的帧数 | 上半球壳连至长尾的帧数 |
|---|---:|---:|---:|
| Jeske，边界系数 1500 | 100% | 61/61 | 61/61 |
| Jeske，边界系数 0 | 0% | 0/61 | 0/61 |
| CUDA，θ=30° | 43.75% | 61/61 | 59/61 |
| CUDA，θ=130° | 37.50% | 1/61 | 0/61 |

在 480–600 ms，Jeske 原文强黏附形成完整包覆和连续下流。CUDA 亲水臂同样形成球底汇流，沿球面的液流更集中，五带周向覆盖有明显缺口。两种方法的强臂在 600 ms 内分别发射 2,590 粒，域内采样峰值却分别为 2,467 与 1,068 粒。原有的赤道壁面湿面积采用更窄的 0.95Δx 距离阈值，强臂尾窗中位数分别约为 1.7% 与 22.1%。体积图和 IPC 对粒子中心到壁面的间隙处理不同，应将近壁面积和壳层连通分别解读。

两种方法弱臂的末段上半球至长尾连通数均为零。CUDA 弱臂在 49/61 帧有部分轴向小带含水，只有一帧同时填满所有小带，足以区分间歇过轴液体与连续下流。四条轨迹的全部外层端点中，深于实际球面三角网格 10⁻⁶Δx 的球内液体中心计数均为 0。外部端点检查不能证明两帧之间的连续无穿透。

![包球亲水和弱黏附，同一时刻的中心剖面](jeske23_results/covered_sphere/comparison_keyframes.png)

[包球视频（中心剖面与斜视）](jeske23_results/covered_sphere/comparison_side_by_side.mp4) · [包球指标表](jeske23_results/covered_sphere/comparison_table.md)

### 流体链

两支斜向射流在 YZ 平面展开第一片宽叶。沿下落方向每 3Δx 分带，限于同时包含两个入口粒子的最大连通液体。每带至少取 12 个粒子比较 X/Z 坐标第 10–90 百分位的宽度，两个相邻带均达到 1.5 倍纵横比才确认叶片取向。在第一片之后，宽轴转至 X 方向才计作下一片正交叶。

在 135 ms 的共同窗内，三个方法在全部 41 个末段采样点均保有首叶。Jeske、CUDA、Akinci 的首叶所在连通体展宽中位数分别为 18.65、23.71、25.69 mm，末段均未检出持续的下一片。Akinci 在约 52–55 ms 有两个短暂正交读数。单独提高 Jeske 到 standard，形成了连续可辨的第二片，在末段 31/31 个采样点检出，距名义对撞面约 51–58 mm。该加密结果只作分辨率敏感性证据。

![流体链同窗对比，沿 YZ 投影](jeske23_results/fluid_chain/comparison_keyframes.png)

[三种方法的多视角视频](jeske23_results/fluid_chain/comparison_side_by_side.mp4) · [流体链指标表](jeske23_results/fluid_chain/comparison_table.md) · [Jeske standard 的 YZ、XY 与斜视图板](jeske23_results/fluid_chain_standard.png)

### 对撞射流水钟

上游水钟由上下两股同轴射流正碰产生，场中没有挡板。环半径取与中心碰撞区连通、沿周向至少覆盖 75% 扇区的液膜。剔除半径 1.2 倍喷口半径以内的供液柱后，逐层取半径中位数；收缩率为 1 减去最下游合格环与最宽环的半径比。缺少较低合格环的帧记为缺测。

| 工况 | 末段最宽环半径中位数 | 末段有内收读数 | 末段收缩率中位数 |
|---|---:|---:|---:|
| 120 ms，base，Jeske | 24.32 mm | 0/21 | N/A |
| 120 ms，base，CUDA | 27.69 mm | 0/21 | N/A |
| 120 ms，standard，Jeske | 20.29 mm | 2/31 | 约 0.04%（仅有效两帧） |
| 120 ms，fine，Jeske | 约 15.8 mm | 41/41 | 约 4.4% |
| 240 ms，深域 standard，Jeske | 约 15.6 mm | 61/61 | 约 19% |

两边在 24 ms 都已出现外扩液膜。72–120 ms 的中心剖面显示 Jeske 仍有连续下垂的两侧膜缘，CUDA 的远端出现间断液团。CUDA 的较大环半径描述横向展开距离，单看该数值无法判断膜的连续性。

![上下射流与外扩液膜的共同中心剖面](jeske23_results/water_bell/comparison_keyframes.png)

深域补跑将出口下移到 −140 mm，保持入口、材料和粒距。standard 在 192–240 ms 的下游环持续向内。在远离供液口的固定截面 Y=−90 mm（带宽 ±2Δx），192、216、240 ms 的连通液体半径中位数依次为 13.40、5.62、4.07 mm。末帧有 2/602 个粒子中心进入距轴一个粒距以内，可见局部接近合拢。仅凭这些粒子无法判定整片液膜已经封闭。分辨率和观察距离均会改变这一判断。[同窗视频](jeske23_results/water_bell/comparison_side_by_side.mp4) · [双方法指标表](jeske23_results/water_bell/comparison_table.md) · [standard 图板](jeske23_results/water_bell_standard.png) · [深域中心剖面与斜视图板](jeske23_results/water_bell_deep_standard.png)

### 静滴黏附锚点

从 `g1_sessile_drop` 复用半径 2 mm 的半球、1,088 个粒子、Δx=0.25 mm 和 40 ms 物理窗。第一次直接使用无厚度平面时，末段三组均没有可辨足迹。为给体积图定义内外侧，改用同一顶面的 2 mm 厚封闭底板，从高一个粒距的相同初态静止释放。足迹取距板 1.6Δx 内的粒子，按 `2 atan2(滴高, 足迹半径)` 计算球冠表观角。三个比值共用同一几何、时钟、测量定义与 Jeske 流体系数 125。

| 边界系数 / 流体系数 | 最后 8 ms 的表观角中位数 | 同窗范围 | 40 ms 端点 |
|---|---:|---:|---:|
| 0 / 125 = 0 | 115.8° | 115.4–116.2° | 116.2° |
| 750 / 125 = 6 | 30.7° | 27.0–35.8° | 27.0° |
| 1500 / 125 = 12 | 10.9° | 10.1–11.6° | 10.1° |

每组尾窗 26 个有效采样点。比值 6 在该尺度的表观角接近 30°，尾窗仍有约 9° 变化。包球强臂沿用论文的比值 12，CUDA 输入为 30°；弱臂则是比值 0 对 130°。这提供了润湿强弱的量化锚点。把经验系数转换为可跨粒距或跨算例使用的平衡接触角，还需要独立的平衡和分辨率验证。[三臂同步图板](jeske23_results/sessile_calibration/comparison_keyframes.png) · [表观角曲线](jeske23_results/sessile_calibration/comparison_curves.png) · [静滴指标表](jeske23_results/sessile_calibration/comparison_table.md)

### 求解成本与审计

每格为原生进程墙钟秒数 / 外层端点的域内液体粒子峰值。外部模型使用 Xeon Platinum 8462Y+ 上的 4 个 OpenMP 线程，CUDA 使用 RTX 4090。计时包含原生读写，不包含统一测量和渲染。一些 CPU 算例和后处理并行执行，表中时间用来核对本机预算。

| base 工况 | Jeske CPU | sphipc_cuda | Akinci CPU |
|---|---:|---:|---:|
| 包球，强润湿，600 ms | 4.14 s / 2,467 | 907 s / 1,068 | — |
| 包球，弱润湿，600 ms | 3.41 s / 1,479 | 762 s / 873 | — |
| 流体链，135 ms | 6.84 s / 11,528 | 621 s / 10,315 | 3.95 s / 8,820 |
| 水钟，120 ms | 3.47 s / 10,350 | 669 s / 7,156 | — |

四条 CUDA 轨迹均通过独立接受段复演和原生事件质量账本检查，接受段内液体对固壁的穿越计数均为 0。外部求解器保存原生帧、粒子出生代次和端点状态，连续 CCD、软体翻转及 GPU 显存均记为 N/A。三个射流算例使用共同的固定视野，分别提供中心剖面或正交投影。8 ms 包球烟测另行走通完整套件、导出和视频生成。在本机分别卸载、安装可选插件后运行全套 pytest，两种环境均通过 68 项测试。

## 论文复现场景

Jeske、Westhofen、Löschner、Fernández-Fernández 与 Bender 的论文发表于 ACM TOG，后在 SIGGRAPH 2024 展示。这里采用官方 Replicability 页指定的三个 JSON。下表的长度、时间、速度均为上游场景数值。三个场景初态液体均为空，沿 +Y 向上，求解器均为三维 DFSPH（`simulationMethod=4`），固定边界使用 Bender 2019 体积图（`boundaryHandlingMethod=2`）。[论文与 DOI](https://doi.org/10.1145/3631936) · [复现场景目录](https://splishsplash.readthedocs.io/en/latest/replicability.html) · [逐文件哈希与许可证](../../cases/external_refs/jeske23/PROVENANCE.md)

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

适配器由独立发行包 `sphbench-splishsplash` 注册两个入口。可用性检查在指定解释器内加载真实 C++ 模块，记录模块与 worker 的 SHA-256。准备输入时要求算例显式给出所选模型的系数。当前原生发射只接受可以复现同一居中格点盘和单层通量的圆口；外流支持整个物理窗有效的单个 AABB 复用域。重排和跨入口复用通过原生 id 加每次发射的新生标识区分，两个入口在标准输出中仍分别对应原始粒子池。

球心移至原点。喷口平面 Y=40.428 mm，球半径 18.183 mm，喷口半径 6 mm，速度 0.2 m/s。链口在 X=±11.25 mm、Y=0，半径 3.825 mm，各 0.6 m/s，考虑重力的名义交汇面 Y=−14.70 mm，盒底 Y=−96 mm。水钟出口 Y=±10.143 mm，半径 5.4 mm，各 0.75 m/s，盒底 Y=−48 mm。球的排水下界为 −85 mm。每支喷口使用有背盖的 40 边形筒，形状取自上游内径和长度。外部 worker 在边界初始化前移除上游附加的喷口壳，保留 IR 显式壁面与上游入口速度驱动。

| 算例 | base / standard / fine 粒距（mm） | 各档不可变液体槽数 | 外层 Δt（ms） | 对比窗 |
|---|---|---|---|---|
| 包球 | 1.714 / 0.800 / 0.632 | 2,627 / 26,727 / 55,963 | 2 / 1.5 / 1 | 600 ms |
| 流体链 | 0.850 / 0.588 / 0.450 | 13,386 / 38,086 / 81,450 | 0.675 / 0.9 / 0.675 | 135 ms |
| 水钟 | 1.200 / 0.831 / 0.635 | 10,626 / 30,140 / 64,350 | 1.2 / 0.8 / 0.6 | 120 ms |

上游粒距乘 L 后依次为 2.000、0.450、0.675 mm。包球 base 采用 7 粒宽的盘，原文为 6 粒宽。一次 11 粒宽、三级细分球的 CUDA 试跑耗时约 13 分钟到达 156 ms；同设置的 Jeske 至 440 ms 仍在球底聚液。7 粒宽、二级细分球的 Jeske 探索窗延至 1.2 s，约 480 ms 后出现连续尾流，故把共同窗定为 600 ms。链和水钟的 base 均为 9 粒宽，standard 为 13 粒宽。槽数是容量，实际域内峰值由轨迹统计。

包球 7 粒宽的弱黏附 CUDA 试算以 4 ms 外步长推进到 414 ms，耗时约 15 分钟。不少 4 ms 尝试达到迭代上限，接受的较短步均为 2 ms。因此正式两臂直接使用 2 ms；共同的 600 ms 物理窗、粒距、几何与材料保持一致。5 粒宽的 Jeske 探索虽然在球底轴线上有液体，末窗仅 15/61 帧能从上半球连通至长尾，故选取 7 粒宽用于定量结论。

流体链首次以 1.35 ms 外步长运行 CUDA，20 分钟时最后接受时刻为 108/135 ms，拒绝日志多次记录达到 80 次 Newton 迭代上限，二分到 0.675 ms 后可以接受。正式 base 将该值直接用作双方外步长。CUDA 用 621 秒完成 200 步，二分拒绝 0 次。较大步长的部分结果保存在本地 `runs/jeske23_physics`。两边的离散口面积与名义进水速度相同，实际入流量受门口占用与出生规则影响。以水钟为例，Jeske 原生发射 10,350 粒，CUDA 的账本记录 8,191 次出生和 2,080 次流出。两边实测单粒质量均约 1.728×10⁻⁶ kg，有效通量和在场粒子数也应结合形态一起看。

三个止损记录的 `run_meta.json` 保留最后接受时刻，旁边的 `native_raw/advance/steps.csv` 和 `rejections.csv` 可追溯每个尝试。这三次均以 partial 归档。11 粒宽包球（本地 `runs/jeske23_physics/single/jeske_covered_sphere/wet/sphipc_cuda/base/20261203T073254Z_fc160b91/run_meta.json`） · 1.35 ms 流体链（本地 `runs/jeske23_physics/single/jeske_fluid_chain/reference/sphipc_cuda/base/20261203T074630Z_380f0d92/run_meta.json`） · 4 ms 弱黏附包球（本地 `runs/jeske23_physics/single/jeske_covered_sphere/weak/sphipc_cuda/base/20261203T081747Z_a8896105/run_meta.json`）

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
$sphere = & $bench suite run jeske_covered_sphere --timeout-s 1800
$chain = & $bench suite run jeske_fluid_chain --solvers jeske23 sphipc_cuda akinci13 --timeout-s 1800
$bell = & $bench suite run jeske_water_bell --timeout-s 1200
$drop = & $bench suite run jeske_sessile_calibration --timeout-s 300
$chainStd = & $bench run jeske_fluid_chain --resolution standard --solver jeske23 --timeout-s 350
$bellStd = & $bench run jeske_water_bell --resolution standard --solver jeske23 --timeout-s 350
$bellFine = & $bench run jeske_water_bell --resolution fine --solver jeske23 --timeout-s 350
$deepBase = & $bench run jeske_water_bell_deep --resolution base --solver jeske23 --timeout-s 350
$deepStd = & $bench run jeske_water_bell_deep --resolution standard --solver jeske23 --timeout-s 350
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

以下命令使用上述完整套件输出重建本报告的材料。索引脚本对每个 MP4 解码至末帧，核对帧数、帧率和时钟，并从完整轨迹重新计算尾窗统计。Git 保存图板、表格、播放时钟和哈希。MP4、逐帧轨迹及原始日志按仓库惯例保存于本机。

```powershell
$evidence = 'docs/reports/jeske23_results'
& $bench compare $sphere --out "$evidence/covered_sphere"
& $bench compare $chain --out "$evidence/fluid_chain"
& $bench compare $bell --out "$evidence/water_bell"
& $bench compare $drop --out "$evidence/sessile_calibration"
Copy-Item "$chainStd/preview/keyframes_sheet.png" "$evidence/fluid_chain_standard.png"
Copy-Item "$bellStd/preview/keyframes_sheet.png" "$evidence/water_bell_standard.png"
Copy-Item "$deepStd/preview/keyframes_sheet.png" "$evidence/water_bell_deep_standard.png"
$comparisons = 'covered_sphere','fluid_chain','water_bell','sessile_calibration' | ForEach-Object { "$evidence/$_" }
.\.venv\Scripts\python.exe scripts/jeske23/summarize_jeske23.py --comparisons $comparisons --extra-runs $chainStd $bellStd $bellFine $deepBase $deepStd --out $evidence
.\.venv\Scripts\python.exe -m pytest -q
```
