# 阶段 3 · CPU 切线止损记录

两轮 CPU 切线实验已叫停。生产求解器停在冻结 S90 的 `25a8746`，两轮的改动作为本目录中的复现补丁保存。第二轮四个静滴均从原始半球起步。60° 在 40 ms 内有 106 次 Newton 触顶拒步，Phase 2R-1 同臂为 7 次。[正式基线](../phase2r1_group1_baseline.md)

| 静滴 | 报告时刻（ms） | 表观角 | ymin/Δx | 累计拒步 | 接受段 Newton 中位数 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 30° | 24.64 | 57.35° | 0.1441 | 85 | 52 |
| 60° | 40 | 61.96° | 0.1473 | 106 | 53 |
| 90° | 40 | 74.14° | 0.1514 | 11 | 28 |
| 140° | 40 | 116.22° | 0.8467 | 8 | 28 |

30° 按指令取 24.64 ms 的第 77 个外帧，累计接受 162 段。停止信号到达时已写到 25.28 ms，原始文件及 `STOPPED.json` 留在本机运行目录。其余三臂均完成 40 ms 并通过独立审计。30° 的质量和几何审计没有整窗结论。[静滴精确读数](round2_sessile.csv)

第一轮自由滴首个触顶步中，从第 5 轮起的 75 个满步方向，实际割线功与搜索模型功之比的中位数为 0.105。36 ms 固定态上，先加带符号逐键曲率再取正部，几何块迹为分项取正部所得值的 47.2%。[方向功记录](first_step_curvature.csv) · [逐键迹](bond_curvature_trace.csv)

## 实验版本

两轮均从求解器提交 `b8aa3d3` 编译。第一轮加入液气几何 PSD、子三角形质心润湿和粒子相对壁面的法向曲率。第二轮在同一算子上增加深度为 6 的 Anderson 混合，使用原 PCG 方向判断收敛，对混合方向执行原始 CCD 和 Armijo 检查。每个子步重建历史。两轮的二进制指纹见[运行记录](provenance.json)。

## 首个失败步

本机可从基准仓直接运行以下 PowerShell 命令。两臂都由现行算例目录生成原始几何及初始速度，无需下载历史轨迹。设置的变量指向归档的第二轮 CPU 可执行文件。

```powershell
$env:SPHBENCH_SPHIPC_CPU = (Resolve-Path runs/phase3_cpu/round2/solver.exe).Path
.\.venv\Scripts\python.exe -m sphbench run g1_cube_to_sphere --arm standard --solver sphipc_cpu --window-s 0.00025 --no-preview
.\.venv\Scripts\python.exe -m sphbench run g1_sessile_drop --arm angle_30 --solver sphipc_cpu --window-s 0.00032 --no-preview
```

自由滴首个 0.25 ms 触顶一次，二分后接受两段。30° 首个 0.32 ms 触顶两次，接受三段。输出目录内的 `native_raw/advance/rejections.csv` 给出原拒步信息，`linear_solves.csv` 给出每次线性求解的原方程真残差，`audit.json` 来自独立接受段回放。[首步原始读数](first_rejections.csv)

在另一台机器上复建候选，可在对应版本的求解器目录应用[第一轮补丁](round1_geometric.patch)，第二轮同时应用[搜索方向补丁](round2_search.patch)。使用仓库常规 Release 配置编译 `sphipc_benchmark_cpu`，将上面环境变量指向生成的 CPU 程序。这些补丁用于复现实验。求解器构建说明（`sphandipc/DEVELOPMENT.md`）

## 快检与计量

持有 Phase 2R-1 归档时，在基准仓运行下列命令。脚本先核对归档 case 的 SHA-256，再取对应外帧的粒子、壁面位置和速度。每个候选采用独立输出目录和可执行文件副本。

```powershell
.\.venv\Scripts\python.exe scripts/archive/phase3_cpu_gate.py runs/replay_s90 path/to/sphipc_benchmark_cpu.exe --set screen
.\.venv\Scripts\python.exe scripts/archive/phase3_cpu_gate.py runs/replay_s90 path/to/sphipc_benchmark_cpu.exe --set angles
```

`screen` 含常规和双倍 γ 的完整 36 ms、30° 冷启动 0–3.2 ms，以及四个角度从原归档 32 ms 状态继续 3.2 ms 的窗口。`angles` 从初始半球连续推进四臂各 40 ms。拒步计入所有二分尝试。Newton 中位数按接受段统计，PCG 中位数按窗口内所有牛顿线性求解统计，两者分母不同。并发运行的 CPU 墙钟仅供诊断。[窗口和原始目录](windows.csv)

第一轮自由滴首个外步及其二分记录了相邻迭代的位移 s、原梯度差 Δg、接受步长 α 和旧梯度 g。实测功为 sᵀΔg，线性模型功取 −αgᵀs，对应已检验原方程残差的 PCG 解。两者之比描述沿实际位移的曲率差。冻结小系统另用独立显式矩阵回代计算真残差。[方向曲率](first_step_curvature.csv) · [CPU/CUDA 对拍](frozen_residuals.csv)

逐键统计从记录的自由滴位置和质量重建压力核、互斥势及液气核的径向和切向几何曲率。分别取正部时，每键迹为径向正曲率加两倍切向正曲率。先相加再取正部时，三个势的带符号径向、切向曲率分别求和，再计算迹。表中只含这三项的 3×3 相对位移块，单位 N/m。可用 `python docs/phase3_cpu/measure_pair_trace.py runs/phase3_cpu/round1/standard_0_36` 重算。[逐键几何曲率](bond_curvature_trace.csv)
