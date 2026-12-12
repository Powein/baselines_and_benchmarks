# Fei 等 2018 · 液滴冲击悬挂织物

[项目主页](https://www.cs.columbia.edu/cg/wetcloth/) · [ACM TOG 论文](https://doi.org/10.1145/3197517.3201392) · [运行索引与指纹](baseline_wetcloth_fei18/index.json) · [逐步读数](baseline_wetcloth_fei18/curves.csv) · [构建、采集与复核](../../scripts/wetcloth/)

复现采用 Fei、Batty、Grinspun 与 Zheng 的 [libWetCloth 作者代码](https://github.com/raymondyfei/libwetcloth/tree/b43993d775a0f9e3a9e32611f26936f2528fac37)（MPL-2.0）。这组实验回答两个问题。液滴会额外压低织物多少？只改变织物的静止接触角参数，布内储液量会怎样变化？

**冲击到 128 ms 时，原始场景的布中心比干布多下挠 9.760 mm。** 把接触角参数从约 90° 调到 40.8° 后，中心进一步下挠 9.308 mm，布内液量增加 8.856 µL。角度同时影响毛细压力与吸液，不能将位移变化全部归因于储液增重。

| 128 ms 读数 | 中心下挠 (mm) | 布内液量 (µL) | 游离液体质心高度 (mm) | 游离液体平均竖直速度 (mm/s) |
|---|---:|---:|---:|---:|
| 干布 | 7.960 | 0 | — | — |
| 作者原始场景，约 90° | 17.719 | 0 | −10.171 | −314.13 |
| 仅改接触角参数到 40.8° | 27.027 | 8.856 | −17.931 | −938.10 |

高度以初始布面为零，向上为正。

![原始冲击过程、布中心位移、游离液体质心与布内储液](baseline_wetcloth_fei18/comparison.png)

## 场景与受控量

原始输入为 [impermeable_small.xml](https://github.com/raymondyfei/libwetcloth/blob/b43993d775a0f9e3a9e32611f26936f2528fac37/assets/general_examples/impermeable_small.xml)。保持原分辨率、材质、重力、初始高度和步长。取 XML 设定的 4 s 中前 128 ms，共 640 步，每步 0.2 ms，记录初态和每一步末态。时间窗涵盖下落和初次冲击，未覆盖排液稳定期。

- 织物为边长 142.56 mm 的三角薄壳，100 × 100 顶点、19,602 面，四角共 64 个顶点带固定标志。静止固相体积分数 0.99，杨氏模量 1.83 MPa。
- 球形源只在初始时刻采样，半径 14.4 mm，中心高 57.6 mm。作者的离散采样得到 9,566 个自由粒子，总液量 8.141034 mL。初始体积取粒子体积和，不能直接代入球形源的解析体积。MAC 网格间距 2.88 mm。
- `native` 读取原始 XML，`repeat` 独立重跑同一文件。`wet` 只将 `restContactAngle` 从 1.5707963268 rad（约 90°）改成 40.8°，后者取自[上游解析器默认值](https://github.com/raymondyfei/libwetcloth/blob/b43993d775a0f9e3a9e32611f26936f2528fac37/libWetCloth/App/TwoDSceneXMLParser.cpp#L1851-L1884)。`dry` 只在液体源上置 `sampled="0"`，保留布的重力响应。

## 测量与解释

80 ms 时，带液两组和干布的中心下挠均为 10.085 mm。96 ms 时，40.8° 组布内已有 0.516 µL 液体，原样与干布的中心位移仅相差 0.013 mm。此时布料下挠主要来自自身运动。128 ms 时，40.8° 组布内储液 8.856 µL，约占初始液量的 0.109%。这是冲击过程中的瞬时储量，不能作为分离后的残留量。

作者的 [WetClothCore](https://github.com/raymondyfei/libwetcloth/blob/b43993d775a0f9e3a9e32611f26936f2528fac37/libWetCloth/Core/WetClothCore.cpp#L190-L277) 进行混合物压力投影，分别向固、液两相施加压力与阻力，隐式更新弹性速度，并在输运后处理吸液、滴落。三维投影图直接使用作者程序的顶点与液粒坐标，深度方向有重叠。图中的抛体曲线由起始质心高度和重力给出，仅作运动参考。

1. 中心下挠取初始离中心最近的四个布顶点的平均负 y 位移。原始与干布在同一时刻的差异衡量液体载荷，不能把干布自重下挠计入冲击效应。
2. 布内液量对薄壳顶点的 `getFluidVol()` 求和。游离液量对 `getFluidIndices()` 指定的当前自由粒子求和，质心和平均竖直速度用同一体积加权。单位从上游 CGS 转换为 mm、mm/s 及 µL。上游的[两个体积辅助函数](https://github.com/raymondyfei/libwetcloth/blob/b43993d775a0f9e3a9e32611f26936f2528fac37/libWetCloth/Core/TwoDScene.cpp#L7746-L7761)命名容易混淆，日志 `Liquid Vol` 按布内、游离、总量依次输出，逐步与观测结果交叉核对。
3. `surfTensionCoeff` 为 72 dyn/cm，但作者场景保持[自由界面曲率张力开关](https://github.com/raymondyfei/libwetcloth/blob/b43993d775a0f9e3a9e32611f26936f2528fac37/libWetCloth/Core/LinearizedImplicitEuler.cpp#L43-L57)关闭。接触角通过[毛细压力中的余弦项](https://github.com/raymondyfei/libwetcloth/blob/b43993d775a0f9e3a9e32611f26936f2528fac37/libWetCloth/Core/TwoDScene.cpp#L563-L570)、[竖向扩散率](https://github.com/raymondyfei/libwetcloth/blob/b43993d775a0f9e3a9e32611f26936f2528fac37/libWetCloth/Core/TwoDScene.cpp#L4099-L4114)和[吸液模型](https://github.com/raymondyfei/libwetcloth/blob/b43993d775a0f9e3a9e32611f26936f2528fac37/libWetCloth/Core/TwoDScene.cpp#L6428-L6436)影响储液。这个输入角不能当作实测接触线角度。
4. 上游[吸液后重标定总量](https://github.com/raymondyfei/libwetcloth/blob/b43993d775a0f9e3a9e32611f26936f2528fac37/libWetCloth/Core/TwoDScene.cpp#L6591-L6604)，体积偏差只用于数值核对。程序允许分裂、合并和重新分配液量，本报告不跨步追踪粒子身份。

四组初始布状态逐字节一致，三次带液运行的初始自由粒子状态也逐字节一致。原样独立重跑与首次运行逐步比较，布中心下挠最大差 1.07 × 10⁻⁷ mm，游离液体质心高度最大差 7.44 × 10⁻⁸ mm。四组共记录 2,560 次固体 PCR，日志中的相对残差均满足 10⁻⁶，带液运行每组各有 640 次压力求解。组内总液量相对初态的最大绝对偏差为 4.58 × 10⁻⁹ mL。原始 90° 参数使用有限小数，个别步的单顶点液量最低为 −5.76 × 10⁻²² mL。统计保留这一微量负值，原始组末态布内总量为零。

**论文定位**为液体与可变形薄壳双向耦合、织物毛细吸液的外部原生参考。场景名中的 `impermeable` 仍对应具有有限孔隙的材料。这里没有与本项目的 P1 四面体同 IR 对齐，也没有执行 IPC 的连续无穿透或单元翻转审计。不能据此比较三维实体零穿透、固体表面残液归属、自由液面张力精度或求解速度。

## 复跑

在基准仓根目录执行。环境为 Windows x64、Visual Studio 2022（MSVC 19.44）、CMake 4.4.4 和基准仓 Python 环境。脚本使用工作区已有的 CMake 及 [oneTBB 2021.9](https://github.com/oneapi-src/oneTBB/tree/a00cc3b8b5fb4d8115e9de56bf713157073ed68c)，缺少时分别使用 PATH 中的 CMake 和仓外新克隆。上游仓库及构建结果放在 `../baselines/`。可通过 `-Root`、`-CMake`、`-TbbSource` 指定路径，非默认仓外目录也需传给采集脚本的 `--base`。

```powershell
./scripts/wetcloth/build.ps1
$python = '.venv/Scripts/python.exe'
& $python -m pytest -q tests/test_wetcloth.py
& $python scripts/wetcloth/reproduce.py --out runs/wetcloth_rerun
& $python scripts/wetcloth/summarize.py runs/wetcloth_rerun runs/wetcloth_rerun/report
```

构建脚本检查两份干净源码的提交，只在构建树的 App 副本里增加只读场景访问、移除无界面时多余的 GLUT 引用。采集入口沿用作者的随机种子、XML 初始化及 `ParticleSimulation::stepSystem`，串行初始化以固定采样，随后每个进程限制 oneTBB 为 12 线程。四组并发时约需 48 个逻辑处理器才能充分并行，磁盘预留 3 GB。也可在同一新输出目录中用 `--arms native` 等参数分组运行，已存在的组会被拒绝覆盖。并行归约可能产生末位差异，复跑应看曲线与量级，原始指纹用于归档核查。

本机原始 XML、逐帧记录、求解日志与指纹保留在 `runs/wetcloth_paper/<arm>/`。本次数据使用 `--exe ../baselines/wetcloth-preview/Release/wetcloth_trace.exe`，与默认构建目录使用同一份构建描述和源码。默认目录也已重新构建并通过原始场景短跑。
