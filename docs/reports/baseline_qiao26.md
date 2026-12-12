# Qiao、Wei 与 Xu · 指定接触角的三维单相 SPH

2026-12-12 · [全部运行及独立审计](baseline_qiao26/index.json) · [外帧数据，SI 单位](baseline_qiao26/curves.csv) · [作者方程回代](baseline_qiao26/equations.json) · [插件](../../plugins/qiao/) · [复跑入口](../../scripts/qiao/reproduce.py)

**60°、90°、120° 三组主对照在两档网格均完成 40 ms。** 两种方法均给出随设定角增大而增高的液滴。120° 时，接触半径的离散判定会显著影响表观角，宜同时展示质量分布和原始剖面。30° 的 Qiao 复现出现越界中止，当前联合解的粗档铺展也明显偏大。极端角度和零张力单列，未根据末帧效果重新选择材料或调节黏附强度。

![加密档实际中心剖面与带重力静态解，虚线为 Bashforth–Adams 轮廓，点线为判定阈值](baseline_qiao26/sections.png)

## 来源与适用范围

Qiao、Wei、Xu 的 [An SPH model with physically prescribed parameters for droplet dynamics on complex surfaces](https://arxiv.org/abs/2607.16670) 是 2026 年 7 月的预印本。依据[正文](https://arxiv.org/pdf/2607.16670)第 3–4 节和作者的 [Zenodo v1.0.0](https://doi.org/10.5281/zenodo.21404140) 中的 [ContactAngle_on_solid.py](https://github.com/weiyifan01/wetting-and-bouncing-validation/blob/Vedio_and_Code_v1.0.0/ContactAngle_on_solid.py)，独立编写 [CUDA FP64 实现](../../plugins/qiao/native/qiao.cu)。只覆盖单液相、固定水平矩形板、均一涂层。没有运行 PySPH 全引擎、复杂表面反弹或三相扩展。作者示例使用零重力球滴，这里使用项目的半球与重力，保留公开程序的作用核和离散系数。不能将本次数据标注为作者原场景结果。

这条基线能从同一 σ、θ 映射到液液和液固相互作用，适合检查给定角度能否稳定转化为铺展差异。它用幽灵粒子采样固体，未实现软体、移动基底、IPC 或发射流出。所有额外离散只存在于外部进程。当前联合解沿用本仓原参数，两边均未通过几何投影、角度拟合或删除粒子修正结果。

## 输入和数值实现

[静滴](../../cases/g1_adhesion_cohesion/g1_sessile_drop.py)为半径 2 mm 的水半球、边长 18 mm 的固定水平板，总质量 16.7552 mg，重力 −9.81 m/s²，ρ₀ = 1,000 kg/m³，ν = 10⁻⁶ m²/s，σ = 0.072 N/m。每档用相同 IR v2 比较两种方法。按 `solids_sha256`、`initial_liquid_sha256`、完整数组和语义字段核验。60° 为基准，角度扫描只改 `physics.equilibrium_angles.0`，关张力只改 `physics.surface_tension`。另在 Qiao 的 30° 和 60° 分别把每帧子步数翻倍，其他输入保持不变。

| 网格 | 粒子数 | d / mm | 外步 / ms | 外帧 | 复现每帧子步数 | 子步 / µs |
|---|---:|---:|---:|---:|---:|---:|
| base | 1,088 | 0.25 | 0.32 | 125 | 52 | 6.154 |
| standard | 3,960 | 0.16 | 0.16 | 250 | 41 | 3.902 |

- 按作者程序取立方样条吸引半径 R = 4d、Wendland 半径 h = R/1.8、一阶绝对矩 M₁ = 31R/70。液液系数 8σ/M₁，液固系数为其 (1+cos θ)/2。后者随涂层变化，不需要逐角拟合。保留 IR 液体质量，墙面格点用 ρ₀d³。取自板下 2h 起每 d 一层、到板前截止，最深层在液体支撑范围外，水平覆盖由板边界裁剪。
- Tait 指数 7，声速 c = 10 m/s，参考体积模量 100,000 Pa。当前联合解输入体积模量 200,000 Pa。黏度按 μ = ρ₀ν，另有人工黏度 α = 0.08、β = 0 和 XSPH 速度修正 ε = 0.5。压缩响应、壁面耗散和时间积分有实质差异。未将测量差异全部归因于润湿势。
- 式 (4.19) 的壁压插值写作 Wendland，公开实现调用立方样条 `kernel_BR`。本次遵从代码并使用 IR 的重力作静水修正。正文式 (4.20) 为 0.1h/c，程序采用 0.062R/c。这里按后者向上取整子步数以精确对齐外帧。积分遵循 [PySPH WCSPHStep](https://pysph.readthedocs.io/en/main/_modules/pysph/sph/integrator_step.html) 的 PEC 预测、评价、校正流程，记录物理速度，另用 XSPH 输运位置。GPU 对压力权重的原子归约可能导致末位差异。当前实现对液体采用全对枚举，计算量为 O(N²)，只用于小规模复核。
- 公共输入用 `sphipc_cpu` 做初态体检，随后独立回放每个已接受位置端点间的线段。原始不可接受的预测或校正位置触发停机。记录中共 24 条完整运行，119,506 段全部通过质量与流固几何审计，另 4 条中止前的 22,544 段单独回放，流固命中为零。单板无固固对或四面体，相关指标不适用。后验回放不能推导出显式方法具有 IPC 保证。墙钟受共享 GPU 影响，Qiao 未采集峰值显存，不作性能排序。

### 作者公式的独立检查

[核对脚本](../../scripts/qiao/check_equations.py)锁定作者源文件 SHA-256 为 `6a0e2c487535ab86ad3c1a4c6f63d42083e25490b15235bda29ae81b91b96806`，只装入核及方程类。对 12 条完整 Qiao 轨迹，读取初始导数，另由相邻校正端点重构第 2 步、约 1/3 窗及末步的预测中点，用独立 KD 树选邻并调用发布的方程方法。共 378 个粒子样本，包含近壁、顶部和高速点。输运速度、加速度和密度变化率分量的最大绝对偏差分别为 1.11 × 10⁻¹³ m/s、1.19 × 10⁻¹⁰ m/s²、2.40 × 10⁻⁸ kg/(m³·s)。这是局部离散一致性核验，不保证整条轨迹与作者引擎逐位相同。子步时钟校验和缺失程序提示在实测后补入适配器，索引保留运行当时的哈希。

## 主对照

表观角采用[项目原探针](../../src/sphbench/probes_group1.py)。高度 H 为最高粒子中心加 d/2。接触半径 a 为距平板不超过 0.95d 的粒子到液体水平质心的最大半径加 d/2。表观角为 2 atan2(H,a)，不能直接等同于微观 Young 角。使用[带重力的 Bashforth–Adams 解](../../src/sphbench/drop_physics.py)对相同体积求参考 H、a，再按相同几何定义换算表观角。

为剔除测角阈值的影响，另按末帧粒子质量归一化，计算高度分布与静态参考的**一维 Wasserstein 距离 W₁**。参考子午线用板处整体竖向力平衡恢复顶点曲率，沿角度积分并回查高度、接触半径和总体积。参考体积按高度切片，用各薄层中心及其体积作为离散分布。1,025 点换到 2,049 点的 W₁ 变化小于 0.003 µm。它衡量沿竖向重新分布所需的平均距离，保留整体离壁位移，不覆盖水平方向或速度差异。40 ms 是共同观察终点，不保证每滴已经达到静态平衡。

| 指定角 | 参考表观角 | 网格 | 当前末帧角 | Qiao 末帧角 | 当前 / Qiao 高度 mm | 当前 / Qiao 竖向 W₁ µm |
|---:|---:|---|---:|---:|---:|---:|
| 60° | 55.60° | base | 51.99° | 58.50° | 1.303 / 1.462 | 36.1 / 38.6 |
| 60° | 55.60° | standard | 51.80° | 63.02° | 1.304 / 1.510 | 28.5 / 72.7 |
| 90° | 83.51° | base | 79.89° | 90.57° | 1.776 / 1.990 | 38.8 / 105.6 |
| 90° | 83.51° | standard | 81.74° | 92.85° | 1.808 / 2.025 | 21.2 / 115.6 |
| 120° | 109.89° | base | 110.08° | 108.99° | 2.288 / 2.292 | 32.6 / 55.6 |
| 120° | 109.89° | standard | 115.82° | 137.13° | 2.405 / 2.378 | 83.4 / 106.7 |

![实际外帧角度与考虑重力的静态参照，缺测时断开](baseline_qiao26/angles.png)

- 两档均有 60° < 90° < 120° 的高度排序。以竖向 W₁ 衡量，六组当前方法在此时刻都更接近静态解。粗档 60° 的末帧表观角反而是 Qiao 更接近静态参考。120° 加密后两种方法的 W₁ 都增大，未显示该角度的空间收敛。
- 120° 加密的 Qiao 最低粒子距墙 0.938d，恰在默认阈值边缘。同一末帧改用 0.75d 时无接触样本，1.15d 时得到 117.00°，比默认读数低 20.13°。当前解的对应三值是 115.85°、115.82°、115.00°。仅凭 137.13° 不能认定真实接触角偏高 17.13°。索引同时记录最后 8 ms 各组的有效测角帧数、中位数和平均高度。
- 60° 的 Qiao 子步减半，粗档末帧角由 58.495° 变为 58.498°，加密档由 63.018° 变为 62.950°。两者变化均小于跨分辨率差异。空间加密时外步也有变化，不能据此估计空间收敛阶。

[base 六路关键帧](baseline_qiao26/base_comparison_keyframes.png) · [standard 六路关键帧](baseline_qiao26/standard_comparison_keyframes.png) · [base 逐组指标](baseline_qiao26/base_comparison_table.csv) · [standard 逐组指标](baseline_qiao26/standard_comparison_table.csv)

## 边界与失败记录

**30°**　各次中止均发生在平板附近。下表最后一列用作者方程在最近的五个预测点上重算下一校正位置的最小有符号间隙，负号表示尝试越界。这一步未写入接受轨迹。重算值只用于定位终止原因。没有把停机时刻当成整篇论文方法的稳定性极限。

| 网格 | 子步数 / 帧 | 最后接受时间 ms | 首个拒绝步 | 预测最小间隙 nm | 校正样本最小间隙 nm |
|---|---:|---:|---:|---:|---:|
| base | 52 | 27.594 | 4485 | −27.18 | −10.00 |
| base | 104 | 15.163 | 4929 | −35.37 | −71.53 |
| standard | 41 | 13.495 | 3459 | 66.22 | −43.48 |
| standard | 82 | 18.876 | 9675 | 233.84 | −28.39 |

减半步长后仍会越界，未添加接触修正。当前解两档均跑完，末帧表观角分别 14.97°、27.09°，带重力的静态参考为 27.05°。对应 W₁ 由 115.2 µm 变为 21.3 µm。粗档的铺展偏差不可忽略。

**140°**　Qiao 两档末帧最低点为 1.044d、1.064d，最后 8 ms 均无 0.95d 以内的测角点。当前解粗档为 127.94°，加密档最低点 1.230d，末段也无有效角度。两边缺测均标 N/A，不将其补为 180°。

**零张力**　两边都完成 40 ms。此臂无静态接触角参照。Qiao 粗档峰速 1.330 m/s，使实测速率与声速比约为 0.133，超出预印本所述的 0.1 选速目标。保留诊断，不能据此声称该臂处于低马赫数精度范围。

## 复跑

在基准仓根目录使用已配置 C++ 编译器与 CUDA 的开发者终端。本机 Windows 使用 VS 2022、CUDA 12.2 和 RTX 4090。先按[工作流](../guides/workflow.md)配置现行 CPU 与 CUDA 程序。作者文件只用于额外的数值回代，来自上述 Zenodo 压缩包，未随基准仓分发。

```powershell
$py = "./.venv/Scripts/python.exe"
& $py plugins/qiao/native/build.py ../baselines/qiao26 --arch sm_89 --allow-newer-msvc
& $py -m pip install --no-deps --no-build-isolation -e plugins/qiao
$env:SPHBENCH_QIAO_BIN = (Resolve-Path ../baselines/qiao26/qiao.exe).Path
& $py -m pytest -q tests/test_qiao.py
& $py scripts/qiao/reproduce.py --verify-only
& $py scripts/qiao/reproduce.py
```

如需同时核对原式，给最后一条命令加 `--source <ContactAngle_on_solid.py 的路径>`。只跑单臂可用 `bench run g1_sessile_drop --solver qiao26 --arm angle_60 --resolution base`。大体积数据保存在新建的 `runs/q/<批次>`，需要为全部子步的坐标、速度、密度和标准轨迹预留磁盘空间。整组复跑入口会先校验六个条件，将三组共同支持的角度送到 `bench compare`，单独登记额外臂和 [子步检查](../../scripts/qiao/step_control.py)，再[汇总](../../scripts/qiao/summarize.py)。

本次实测分别执行各臂，再由 `suite verify` 与 `compare --runs` 逐项复核输入并归档。集成入口验证过预检阶段。原件位于 `runs/qnr/single`、`runs/qq/single` 和 `runs/qdt/9701e1f8`。同机位视频在 `runs/qv/g1_sessile_drop/<批次>/compare/comparison_side_by_side.mp4`。批次号、程序与视频指纹、全部中止前缀的独立检查保存在索引。
