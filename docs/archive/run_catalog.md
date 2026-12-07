# 历史运行索引

工作区内的原始数据位于 `sphandipc_bench/runs/`。表中提交属于基准仓，记录报告发布阶段。组内的 `run_meta.json` 区分完成与部分窗口，影片旁的 `comparison_manifest.json` 给出实际配对运行。

| 本地目录 | 用途 | 实验和结论 | 报告及提交 |
|---|---|---|---|
| `g4_v2_production/`、`g4_v2_final_verify/`、`g4_v2_verified/` | Group 4 V2 展示版 | 72,416 粒封闭玻璃腔双鸭海绵挤水完整 336 ms 双臂轨迹、Review 序列与套件核验（0/0/0）。 | [Group 4 V2](../reports/group4_sponge_squeeze_v2.md) |
| `g4_refined/`、`g4_hero/`、`g4_hero_diagnostics/`、`g4_pilots/` | Group 4 V1 基线与预演 | 3,672 粒单鸭圆杆海绵 216 ms 双臂轨迹、独立预演及加密步长诊断（0/0/0）。 | [Group 4 V1](../reports/group4_sponge_squeeze_v1.md) |
| `g3_verify/`、`g3_ball_geometry_verify/`、`g3_jet_verify/`、`g3_withdrawal_verify/`、`g3_order_verify/` | 三档输入体检 | 42 份主套件与 8 份补充 P1/P2 输入的单变量和原生净空记录。 | [Group 3](../reports/group3_soft_wet_ipc.md) |
| `g3_ball_linear/`、`g3_base/`、`g3_withdrawal/` | 湿软体碰撞与浸提 | 标准双球、base 射流与背夹浸提的完整窗、探针和独立审计。 | [Group 3](../reports/group3_soft_wet_ipc.md) |
| `g3_pilots/`、`g3_dorsal_pilots/`、`g3_order_pilots/`、`g3_diagnostics/` | 收敛诊断 | 接受段前缀、拒步和一外步湿干对照。`g3_full/`、`g3_p2_repro/` 保留未通过直边子元认证的 P2 双球。 | [Group 3](../reports/group3_soft_wet_ipc.md) |
| `phase2r1/` | 物理基线 | Group 1 五套件 18 臂的完整 CUDA 窗口，可从 single 下的原生阶段复核端点和材料。 | [653fc18](phase2r1_group1_baseline.md) |
| `phase2r1_verify/` | 基线输入 | 24 份三档算例包及体检，供重导输入和哈希复核。 | [653fc18](phase2r1_group1_baseline.md) |
| `phase2_gate/` | 中间对照 | 从相同检查点比较 short 与 cutoff 的实际作用域，另有静滴 Newton、主机耗时与 CUPTI 剖析。 | [5b6c2d7](surface_physics_gate.md) |
| `phase2_gate_controls/` | 中间对照 | 30° 静滴、标准自由滴及亲水下板三组控制窗口。 | [5b6c2d7](surface_physics_gate.md) |
| `surface_followup/` | 材料筛选 | D90、D94、P90、S90 的平面标定及单倍、双倍张力自由滴。准备态和实际推进分别留存。 | [b464536](surface_followup_gate.md) |
| `phase3_cpu/` | 已停止的候选 | S90 的外函数与几何曲率切线试验；逐键曲率、静滴和自由滴窗口保留供解释收敛。 | [8721b18](phase3_cpu/README.md) |
| `phase3_signed/` | 材料选择依据 | 同一 CPU 求解器比较 S90 与原材料。有符号切线改善收敛，原材料保留正的自由滴维里压差。 | [7d536f4](phase3_cpu_convergence.md) |
| `phase3_group1/` | 先导窗 | 标准自由滴与 30° 静滴两个 CUDA 冒烟窗，定位黏性稀疏装配开销。 | [c47db9a](../reports/group1_adhesion_cohesion.md) |
| `phase3_group1_final/` | 阶段对照 | 带符号 CUDA 第一套 18 臂与独立冒烟记录，可与后续 closeout 配对。 | [c47db9a](../reports/group1_adhesion_cohesion.md) |
| `phase3_group1_extra/` | 补充分辨率 | 标准档亲水毛细管前 0.5 ms、两个接受段，result.json 记录审计。 | [c47db9a](../reports/group1_adhesion_cohesion.md) |
| `phase3_closeout_pilot/` | 先导窗 | 正式收口前的静滴试跑，供检查受控输入与接受段。 | [1b5dd65](../reports/group1_adhesion_cohesion.md) |
| `phase3_closeout_profile/` | 中间剖析 | 软板涂层压合的原生短窗与 cupti-press 采样。 | [1b5dd65](../reports/group1_adhesion_cohesion.md) |
| `phase3_closeout_warp_profile/` | 中间剖析 | 软板同场景的 warp 版本短窗，配合上一项查看内核开销。 | [1b5dd65](../reports/group1_adhesion_cohesion.md) |
| `phase3_closeout/` | 正式复测 | CCD 与带符号壁面收口的 18 个正式臂。closeout_arms.csv 和 qualification.json 定位原始阶段及求解器 f0f0111。 | [1b5dd65](../reports/group1_adhesion_cohesion.md) |
| `group2_verify/` | 输入预检 | 液冠、绕球、双射流与水钟的 51 份三档配置及原生输入。 | [d26366b](../reports/group2_mesoscale_fluid.md) |
| `group2_release_verify/` | 发布预检 | 重导 51 份 Group 2 输入，对照正式材料与运动时钟。 | [d26366b](../reports/group2_mesoscale_fluid.md) |
| `group2_mesoscale/` | 正式与部分窗 | 四类流动的 16 个完整、2 个部分运行，报告另计补跑水钟。双射流短窗使用此处的标准水输入。 | [d26366b](../reports/group2_mesoscale_fluid.md) |
| `group2_clock_verify/` | 输入预检 | 水钟发射时钟的 15 份配置，核对步长与注入周期。 | [d26366b](../reports/group2_mesoscale_fluid.md) |
| `group2_clock_retry/` | 正式补跑 | 高张力闭合水钟按对齐后的发射时钟完成，补入 Group 2 对照。 | [d26366b](../reports/group2_mesoscale_fluid.md) |
| `group2_standard/` | 部分窗 | 0.24 mm 标准档水钟两条预算截止记录，读数限于已接受时间。 | [d26366b](../reports/group2_mesoscale_fluid.md) |
| `group2_core_review/` | 回放证据 | 四类流动与高张力水钟的对照曲线、关键帧、影片和来源清单。 | [d26366b](../reports/group2_mesoscale_fluid.md) |
| `jeske23_smoke/` | 冒烟 | 包球与静滴的早期适配、输出和测量检查。 | [b940514](../reports/baseline_jeske23_setup.md) |
| `jeske23_calibration/` | 标定对照 | 六条静滴标定结果，用于比较 Jeske 黏附比与表观角。 | [b940514](../reports/baseline_jeske23_setup.md) |
| `jeske23_sphere_trials/` | 分辨率筛选 | 包球按入口粒子宽度 5、7、9、11 分组，五条完成记录。 | [b940514](../reports/baseline_jeske23_setup.md) |
| `jeske23_physics/` | 探索与止损窗 | 包球、流体链与水钟共 8 条完成、3 条 partial。失败输入和最后接受时刻保留。 | [b940514](../reports/baseline_jeske23_setup.md) |
| `jeske23_resolution/` | 分辨率对照 | 流体链与水钟各一条完成记录，供原通量和几何分辨率复核。 | [b940514](../reports/baseline_jeske23_setup.md) |
| `jeske23_refined_smoke/` | 冒烟 | 加密包球的原生推进与输出检查，一条完成记录。 | [b940514](../reports/baseline_jeske23_setup.md) |
| `jeske23_sphere_refined_clock/` | 时钟对照 | 三条包球细时钟记录，用于比较弱黏附与润湿窗口。 | [b940514](../reports/baseline_jeske23_setup.md) |
| `jeske23_final_smoke/` | 发布前冒烟 | 最终配置下单条包球检查，供核对正式批次。 | [b940514](../reports/baseline_jeske23_setup.md) |
| `jeske23_final/` | 阶段对照 | 14 条完成记录，覆盖包球、链、常规及深域水钟。 | [b940514](../reports/baseline_jeske23_setup.md) |
| `jeske23_release/` | 发布对照 | 13 条完成记录，包含静滴标定与三个 Jeske 场景族。报告逐臂登记实际采用的运行。 | [b940514](../reports/baseline_jeske23_setup.md) |
| `jeske23_verified/` | 输入预检 | 包球、流体链和水钟的 14 份配置及原生资源核验。 | [b940514](../reports/baseline_jeske23_setup.md) |
| `alignment/` | 双向材料对照 | 包球与水钟的 24 条材料、入口对照及 verified 输入。用于低黏形态与逐口发射复核。 | [853afca](../reports/baseline_jeske23_alignment.md) |
| `alignment_full/` | 正式补窗 | 包球与水钟共四条完成记录，含三条 CUDA 和一条 Jeske 运行，配对选择见双向对齐报告。 | [853afca](../reports/baseline_jeske23_alignment.md) |
| `jeske23_long_window/` | 正式长窗 | 19 条包球与深域水钟轨迹，覆盖长窗高低黏、半径匹配及单变量实验。 | [2196d95](../reports/baseline_jeske23_long_window.md) |

## 主仓本地实验

| `sphandipc/results/` 下的位置 | 实验、用途与证据 |
|---|---|
| `phase2_gate/` | 原阶段 2 的 cutoff/short 势、主机与 CUPTI 探针源码、可执行文件及 bulk 见证。[物理门控](surface_physics_gate.md) |
| `phase3_curvature/` | CPU Newton 曲率候选的源码、对象文件和程序。[曲率与自由滴对照](phase3_cpu/README.md) |
| `cuda_performance_20261204/` | 首轮原报告、逐帧读数及本地工作档案 `overnight_20261204.zip`。[四窗汇总](../reports/perf_cuda_20261204/round1/README.md) |
| `cuda_performance_round2_20261204/` | 二轮原报告、逐帧读数及本地工作档案 `round2_work_20261204.zip`。[七窗汇总](../reports/perf_cuda_20261204/round2/README.md) |
| `cleanup_20261204/` | 仓库整理后的双射流和湿软板短窗。保留四组成对运行的原始输出、物理量与独立审计。[与 5644f4f 对照](../reports/perf_cuda_20261204/cleanup_regression.md) |
| `wet_perf_20261205/` | 复杂湿接触软体 CUDA 加速实测（线搜索表面能复用 + 速度自适应候选余量 + FP32 区间 BVH 裁剪），含 37,440 粒扩展测试。[2026-12-05 性能实测](../reports/perf_cuda_20261205/README.md) |

更早的规格、求解器与基准仓历史快照存放在工作区上层的 `archive/` 目录（不随本独立仓库分发）。
