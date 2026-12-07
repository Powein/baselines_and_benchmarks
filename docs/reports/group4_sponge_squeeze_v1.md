# Group 4 · 开孔海绵挤水与自由浮鸭

开张力主臂在降雨结束时存住 **308.62 mg** 孔内水。压板随后将海绵实际压缩 **65.36%**，孔壁产生自接触，水穿过七根圆杆之间的空隙，流进初始为空的鸭池。鸭的质心最高升高 **3.52 mm**。在最后 20 ms，全部 161 个接受态都没有鸭与固体的活跃接触约束，平均液体向上反力为自重的 **108.5%**。红鸭在这段漂浮中翻了身，216 ms 的材料倾角为 **173.1°**。浮力与接触复查（本地 `runs/g4_refined/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/base/checkpoint_continuation/duck_dense_support.json`）

## 按物理读数选镜头

![同一相机下五个时刻的开、关张力对照](group4_sponge_squeeze/refined/rendered_comparison.png)

55 ms 的正视切面可看孔内水。开、关张力时，孔内液量分别为 **308.62、62.10 mg**，格栅下分别为 **120.05、445.09 mg**。100 ms 可看压至格栅的孔壁。140 ms 的主臂已有 **83.05 mg** 进入鸭池，正在回弹的海绵与鸭池间仍连着一股水。164 ms 时槽内达到 **187.44 mg**，鸭的质心已抬升 **1.02 mm**，倾角为 **62.6°**。216 ms 的水线近景可与相同机位的雨后画面对照。[140 ms 主臂材质帧](group4_sponge_squeeze/refined/with_surface_tension/frame_0140.0ms.png) · [水线近景](group4_sponge_squeeze/refined/rendered_well.png) · [机制剖面](group4_sponge_squeeze/refined/mechanism_closeups.png) · [同步视频](group4_sponge_squeeze/refined/comparison_side_by_side.mp4)

## 同量降雨的两条轨迹

每格前值为开张力，后值为关张力。前两列液量可以相互重叠，中央槽内液量是格栅下液量的一部分。质心抬升均相对各自的干态初始位置。

| 时刻与状态 | 孔内水（mg） | 格栅下水（mg） | 中央槽内水（mg） | 鸭质心抬升（mm） |
|---|---:|---:|---:|---:|
| 55 ms · 降雨结束 | 308.62 / 62.10 | 120.05 / 445.09 | 0 / 19.63 | −0.14 / −0.13 |
| 100 ms · 下压结束 | 203.67 / 8.12 | 262.75 / 670.09 | 0 / 211.22 | −0.14 / +2.64 |
| 124 ms · 保压结束 | 144.02 / 1.89 | 336.36 / 688.21 | 9.06 / 217.26 | −0.16 / +3.83 |
| 164 ms · 抬板结束 | 277.66 / 0 | 304.84 / 692.55 | 187.44 / 220.28 | +1.02 / +4.14 |
| 216 ms · 末态 | 294.46 / 0 | 317.87 / 693.12 | 219.15 / 218.01 | +2.81 / +3.59 |

55 ms 时主臂孔内标记到 **1,635 个粒子**。沿原始 ID 追到末帧，其中 **138.55 mg** 至少一次到达格栅下，**86.83 mg** 在箱内向下穿过落水腔中面，**78.90 mg** 进入过中央槽。对照的对应三项为 **62.10、59.46、13.59 mg**。118 ms 的图中紫点为同一批孔内水。以该帧为中心的 4 ms 内，主臂有 10.57 mg 标记水首次穿过虚线，对照为 2.45 mg。这能从混合来水中认出确实来自海绵的部分。[排液来源图](group4_sponge_squeeze/refined/drainage_tracers.png) · [追踪统计](group4_sponge_squeeze/refined/drainage_tracers.json)

主臂下压结束时，高度损失为 **62.01%**，海绵单体已有 **35 个**活跃自接触约束。保压结束时，高度损失达到 **65.36%**。关张力臂的全程最大高度损失为 **55.56%**。以降雨末 5 ms 的静止板反力为基准，下压末 5 ms 的额外平均下压力分别为 **113.01、63.38 mN**。按整板面积 21.0 × 18.4 mm² 折算，名义压强分别为 **292、164 Pa**。回弹至 216 ms 时主臂恢复了初始高度的 98.1%，仍有 294.46 mg 水留在孔内。[双臂物理曲线](group4_sponge_squeeze/refined/comparison_curves.png) · [逐阶段读数](group4_sponge_squeeze/refined/stage_readings.csv)

从格栅侧方看，关张力臂从敞开的前端滑出。164 ms 已有 **44.3%** 的海绵节点质量超过杆端，216 ms 达到 **100%**，此时竖直包围高度主要反映翻落姿态。开张力臂末帧的端外质量占比只有 **0.083%**，骨架仍托在杆上。图中两条虚线标出真实杆端。[格栅侧视图](group4_sponge_squeeze/refined/rail_end_views.png)

关张力臂的鸭更早浮起，164 ms 时抬升 **4.14 mm**，倾角仅 **7.2°**。178–198 ms 的 161 个接受态中鸭与固体均无活跃接触，最低离底 **3.42 mm**，平均液体托力为自重的 **105.7%**。随后鸭漂到槽后斜面，末帧有 3 个活跃固体接触约束，末 20 ms 的平均液体托力降至自重的 **51.2%**。观看直立浮鸭可选对照的抬板末段，观看强排流下的翻滚可选主臂的末段。[对照鸭侧面 · 164 ms](group4_sponge_squeeze/refined/no_surface_tension/duck_profile/frame_0164.0ms.png) · [主臂鸭侧面 · 216 ms](group4_sponge_squeeze/refined/with_surface_tension/duck_profile/frame_0216.0ms.png) · 对照逐接受态复查（本地 `runs/g4_refined/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/checkpoint_continuation/duck_dense_support.json`）

鸭头确有水经过。按同一材料头部表面外 1.25 个粒距的范围，两臂每 2 ms 采样得到的最大近头液量为 **10.57、8.31 mg**。主臂水团与水柱或池水相连，整段未识别到满足尺寸和隔离条件的独立挂珠。对照的一个 1.32 mg 小水团可追踪 4 ms，终点为 104 ms。该粒距支持观察头部湿润，对稳定挂珠的证据有限。主臂鸭头记录（本地 `runs/g4_refined/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/base/checkpoint_continuation/duck_head_wetting.csv`） · 对照鸭头记录（本地 `runs/g4_refined/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/checkpoint_continuation/duck_head_wetting.csv`）

| RTX 4090 · 双精度 Release | 接受段 / 二分拒步 | 流固 CCD / 固固 CCD / 翻转 | 段内最小 det F | 求解段计时 | 峰值显存 |
|---|---:|---:|---:|---:|---:|
| 开张力 | 1,618 / 2 | 0 / 0 / 0 | 0.32686 | 3 h 49 min 46 s | 3,202 MiB |
| 关张力 | 1,616 / 0 | 0 / 0 / 0 | 0.35483 | 1 h 10 min 40 s | 847 MiB |

两臂的 3,672 个液粒始终存在，初、末液体总质量均为 **693.11555 mg**，活动液体质量相对漂移为 0，独立质量预算残差均为 **3.36 × 10⁻¹⁸ kg**。表中耗时为本机共享 RTX 4090 时各原生求解段计时之和，含本轨迹上的拒步开销。求解器为 `31de0965` 的双精度 Release 构建。仓库测试 **102 项通过**。[双臂核验与视频信息](group4_sponge_squeeze/refined/verification.json) · [同步关键帧](group4_sponge_squeeze/refined/comparison_keyframes.png)

## 正式轨迹与渲染入口

正式档从同一份干海绵、空水槽和 27 滴雨开始，使用 3,672 个固定液粒、4,922 个海绵 P1 四面体、1,697 个自由鸭单元和 216 个压板单元。根据湿态步时，完整双臂选用 0.58 mm 粒距。0.44 和 0.35 mm 的两档同雨量初态也已构造并通过测试，分别有 8,208 和 16,848 个液粒，本次 216 ms 结果均取自 0.58 mm 档。`bench suite verify` 逐字段核验两臂的唯一差异为 `physics.surface_tension`。初态 `contact-health` 均通过，静止反力为 0，最小流固间距为 0.800 mm，固固有效激活距离为 0.0642 mm。注册套件核验（本地 `runs/g4_registered_refined/g4_sponge_squeeze/20261204T231055Z_68ef02d2/suite_manifest.json`）

两臂各自保留 0–92 ms 的原始 CUDA 接受记录，再从各自的 92 ms 检查点继续。外步在 0–92、92–124、124–216 ms 分别为 0.25、0.0625、0.125 ms。92.5 ms 是细步长区间的第一个检查点，压板保持同一速度。每次交接逐字节核对原生位置和速度。整个时钟、初态二进制数组和输入哈希与注册构造器一致。主臂原生记录与交接哈希（本地 `runs/g4_refined/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/base/checkpoint_continuation/native_sources.json`） · 对照原生记录与交接哈希（本地 `runs/g4_refined/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/checkpoint_continuation/native_sources.json`）

每臂的 Review 都含 **405 份 PLY、405 份 OBJ、405 份 VTU**。逐帧重读核对了 3,672 个液粒的位置、速度、密度、ID，3,622 个表面三角形和 13 个材质分组，以及 6,835 个四面体的连通关系和逐单元 `det_F`。渲染前可先从下表打开序列目录，或用帧清单读取非均匀的真实时间戳。完成套件索引（本地 `runs/g4_refined/suite_manifest.json`） · 主臂逐帧复核（本地 `runs/g4_refined/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/base/checkpoint_continuation/review_validation.json`） · 对照逐帧复核（本地 `runs/g4_refined/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/checkpoint_continuation/review_validation.json`）

| RTX 4090 正式运行 | 所有接受态与原生审计 | 可直接导入的 Review 序列 |
|---|---|---|
| 主臂 · 0.072 N/m | 标准轨迹（本地 `runs/g4_refined/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/base/checkpoint_continuation/standard_trajectory/index.json`） · 审计（本地 `runs/g4_refined/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/base/checkpoint_continuation/audit.json`） · 成本（本地 `runs/g4_refined/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/base/checkpoint_continuation/cost.json`） | 序列目录（本地 `runs/g4_refined/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/base/checkpoint_continuation/review_seq/`） · 帧清单（本地 `runs/g4_refined/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/base/checkpoint_continuation/review_seq/sequence_manifest.json`） |
| 对照 · 0 N/m | 标准轨迹（本地 `runs/g4_refined/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/checkpoint_continuation/standard_trajectory/index.json`） · 审计（本地 `runs/g4_refined/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/checkpoint_continuation/audit.json`） · 成本（本地 `runs/g4_refined/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/checkpoint_continuation/cost.json`） | 序列目录（本地 `runs/g4_refined/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/checkpoint_continuation/review_seq/`） · 帧清单（本地 `runs/g4_refined/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/checkpoint_continuation/review_seq/sequence_manifest.json`） |

## 场景和测量口径

27 个半径 1.83 mm 的雨滴共 693.116 mg，从压板下方以 0.18 m/s 的初速落入开孔穹顶。亲水孔壁为 30°，水的表面张力为 0.072 N/m。对照只将表面张力改为零。穹顶、鸭和压板均使用正向 P1 四面体，流体直接穿过显式建模的孔道。下槽初始为空。宽腹红鸭质量 12.931 mg，密度 390 kg/m³，全部节点自由。压板在 55 ms 开始接近，80–100 ms 以 0.375 m/s 压缩 7.50 mm，保压到 124 ms，随后用 40 ms 回升 8.50 mm，静置到 216 ms。[算例](../../cases/g4_hero_wet_ipc/g4_sponge_squeeze.py) · [受控套件](../../suites/g4_sponge_squeeze.json)

海绵使用一个连通的骨架，其封闭外表面的 Euler 示性数为 −10，对应 6 个贯通柄。七根圆杆向敞开的箱体正面延伸，下方斜面向 10.4 × 8.2 mm 的中央浅槽汇流。穹顶骨架杨氏模量为 3.8 kPa，鸭为 64 kPa。白色压板上表面受驱，2 MPa 的底层与海绵和水一同求解。该构图取自 Probst 与 Teschner 的海绵实验。作者在图 22 的说明中记录了其粒子海绵与格栅的局部穿透。[论文 §6.6.2、图 22](https://cg.informatik.uni-freiburg.de/publications/2024_TOG_unifiedPressureSurfaceTensionFriction_v2.pdf#page=19)

孔内液量统计粒心落在当帧骨架凸包内、距包络至少半个粒距的质量。该口径排除外表面的薄膜，对敞口凹部仍有包络近似。格栅下液量统计低于杆底的粒子，中央槽内液量统计位于槽底与 2.6 mm 槽唇之间的粒子。两项均为当帧库存。另在降雨末帧标记孔内每个粒子 ID，统计它首次越过杆底、在箱内向下穿过落水腔中面（高度 6.625 mm），以及进入中央槽的时间。每个 ID 只计一次。压缩率取骨架实际高度相对参考高度的损失。鸭的升高取质量加权质心相对初态的位移，另测最低节点离底间隙和材料姿态倾角。独立原生审计逐段检查流固 CCD、固固 CCD 与四面体定向。[探针](../../src/sphbench/probes_group4.py) · [排液粒子追踪](../../scripts/group4/g4_sponge_drainage.py)

<details>
<summary>选型依据与独立分项实验</summary>

### 压板行程与雨量选择

15 滴、0.44 mm 的慢压试验在 80 ms 储水 306.28 mg。64 ms 下压行程结束时，实际压缩 52.22%，孔内还剩 246.58 mg。圆杆上下沿之间已有 126.67 mg，真正低于杆底的只有 0.51 mg。此时海绵单体重放得到 0 个活跃自接触约束。这条慢速轨迹跑满 216 ms 后，313.54 mg 又留在孔内，槽内为 0，鸭质心比初态低 0.147 mm。1,729 个接受段全程 0/0/0。慢压阶段证书（本地 `runs/g4_release/g4_sponge_squeeze/20261204T174432Z_934d58be/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/standard/20261204T174432Z_a319b8d0/stage_checks/squeeze.json`）

从同一份 80 ms 液固位置、速度和参考构形重新进 CUDA，改为 20 ms 下行 7.50 mm，压缩增至 62.43%，杆底以下达到 36.14 mg，海绵单体出现 37 个活跃自接触约束。压缩段全程 0/0/0。最终两臂沿用这一快速行程，加至 27 滴以提高总供水量，并从空槽、干海绵和相同雨滴初态分别起算。检查点与驱动（本地 `runs/g4_fast_stroke/with_surface_tension/source.json`） · 快速压缩结果（本地 `runs/g4_fast_stroke/with_surface_tension/results.json`） · 海绵自接触（本地 `runs/g4_fast_stroke/with_surface_tension/impact_squeeze/sponge_only_endpoint.json`）

15 滴慢压的无张力臂也完成了 216 ms。末帧中央槽内 218.88 mg，鸭质心升高 2.207 mm，最低点离槽底 2.176 mm。196–216 ms 的平均液体竖直反力为自重的 106.6%，期间全部 161 个接受态重查，鸭与所有固体的活跃约束均为 0。这份较小雨量的序列提供了另一组末帧仍在水面上的镜头。两臂各 1,729 个接受段，均为 0/0/0。同步关键帧（本地 `runs/g4_release/g4_sponge_squeeze/20261204T174432Z_934d58be/compare_all_views/comparison_keyframes.png`） · 末帧水线近景（本地 `runs/g4_release/g4_sponge_squeeze/20261204T174432Z_934d58be/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/standard/20261204T201302Z_6c171150/waterline_216/frame_0216.0ms.png`） · 无张力 Review（本地 `runs/g4_release/g4_sponge_squeeze/20261204T174432Z_934d58be/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/standard/20261204T201302Z_6c171150/review_seq/sequence_manifest.json`）

### 分项 CUDA 实验

15 滴低雨量原型在 0.35 mm 下的 9,360 粒子试跑在水滴撞入孔壁后明显变慢。16.50–18.25 ms 两个检查点间实耗约 386 s，含拒步重算和同卡预演。该档在 20 ms 外步边界收口，独立回放 47 个接受段，0/0/0，导出 11 个 Review 帧。其 0.44 mm 档有 4,560 粒子，保留同一液量、6,835 个四面体和压板轨迹。在相同 0.50 ms 外步的 20 ms 开张力预跑中，0.35 / 0.44 mm 两档的孔内水分别为 117.99 / 113.75 mg，压缩率为 13.65% / 14.24%。这次加密覆盖入孔早期。细档接受段审计（本地 `runs/g4_production/g4_sponge_squeeze/20261204T161316Z_c18b7b7a/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/standard/20261204T161317Z_2ae33fb6/accepted_prefix/audit.json`） · 20 ms 序列（本地 `runs/g4_production/g4_sponge_squeeze/20261204T161316Z_c18b7b7a/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/standard/20261204T161317Z_2ae33fb6/accepted_prefix/review_seq/sequence_manifest.json`）

0.44 mm 档从同一个 33 ms 检查点推进到 34 ms。原先两个 0.50 ms 接受步合计 125.6 s，改用四个 0.25 ms 外步实耗 35.6 s，八个 0.125 ms 外步实耗 29.4 s。两次重放均为 0/0/0。0.25 与 0.50 ms 两轨迹终点的粒子位置 RMS 差为 0.0175 mm。15 滴慢速双臂统一采用 0.125 ms 外步。27 滴快速试验选用 0.58 mm 粒距和 3,672 个液粒，早期外步为 0.25 ms。相同 27 滴的 0.44 mm 档有 8,208 个液粒，0.35 mm 档有 16,848 个。0.25 ms 重放（本地 `runs/g4_dt_replay/33ms_0p25ms/solver_command.json`） · 0.125 ms 重放（本地 `runs/g4_dt_replay/33ms_0p125ms/solver_command.json`）

| 分项 | 实测结果 | 本地证据 |
|---|---|---|
| 干压，109 ms | 最高压缩 51.72%，段内最小 det F 为 0.49793。末帧单独重查海绵得到 42 个活跃自接触约束。110 个接受段，1 次二分，固固 CCD 与翻转均为 0 | 审计（本地 `runs/g4_pilots/g4_pilot_press/with_surface_tension/sphipc_cuda/base/20261204T160859Z_026705a2/audit.json`） · 单体接触复核（本地 `runs/g4_pilots/g4_pilot_press/with_surface_tension/sphipc_cuda/base/20261204T160859Z_026705a2/sponge_self_contact.csv`） |
| 七滴雨，55 ms | 同一批 952 个粒子。开启张力后孔内 156.67 mg、格栅下 0 mg，关闭后分别为 21.33 与 125.71 mg。两臂均为 0/0/0 | 开启（本地 `runs/g4_pilots/g4_pilot_rain/with_surface_tension/sphipc_cuda/base/20261204T160337Z_63b9e072/summary.json`） · 关闭（本地 `runs/g4_pilots/g4_pilot_rain/no_surface_tension/sphipc_cuda/base/20261204T160337Z_81be55cc/summary.json`） |
| 自由浮鸭，100 ms | 均匀密度初版在预装水的槽内升高 1.840 mm，末 20 ms 平均液体向上反力为自重的 97.2%，终态倾角达 98.5°。另用带明显鸭喙的网格关闭张力，仍升高 1.278 mm、离底 1.361 mm，倾角 30.4°。两次均为 0/0/0 | 初版开张力轨迹（本地 `runs/g4_pilots/g4_pilot_float/with_surface_tension/sphipc_cuda/base/20261204T160223Z_2bdea941/standard_trajectory/index.json`） · 改形鸭关闭张力（本地 `runs/g4_pilots/g4_pilot_float/no_surface_tension/sphipc_cuda/base/20261204T161517Z_42a549c1/summary.json`） |
| 均匀密度宽腹鸭，100 ms | 腹宽增至 5.05 mm，保持头部几何和密度。质心升高 1.560 mm、最低点离底 1.669 mm，倾角 15.8°。末 20 ms 平均液体向上反力为自重的 102.3%，0/0/0 | 求解关键帧（本地 `runs/g4_wide_float/g4_pilot_float_wide/with_surface_tension/sphipc_cuda/base/20261204T173615Z_4e87c1fc/preview/keyframes_sheet.png`） · 逐帧观测（本地 `runs/g4_wide_float/g4_pilot_float_wide/with_surface_tension/sphipc_cuda/base/20261204T173615Z_4e87c1fc/metrics.csv`） |

另一条预演把下腹和上体密度分别设为 1,040 与 140 kg/m³。100 ms 时质心抬升 2.244 mm、离底 1.941 mm，倾角仍达 90.4°。宽腹鸭使用均匀密度。水槽预演从接近完全浸没开始，正式两臂从空槽接雨开始。配重预演（本地 `runs/g4_pilots/g4_pilot_float_ballasted/with_surface_tension/sphipc_cuda/base/20261204T161628Z_4546f495/summary.json`）

窄体鸭、持续保压的 0.58 mm 无张力原型已跑满 216 ms。全程 0/0/0、液量漂移为 0。末态小鸭升高 2.279 mm，倾角 87.9°。海绵约 62.4% 的节点质量越过格栅端部。用同一条轨迹的 144 ms 检查点实跑短保压和抬板，海绵高度从保压末的 3.74 mm 回到抬板末的 8.81 mm，216 ms 时端外质量占比降到 25.0%。两条路径都出现了绕杆端的悬垂。下一轮由此选用宽腹鸭和抬板，并从初态分别重算。原型完整序列（本地 `runs/g4_base/single/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/20261204T162208Z_08316c68/review_seq/sequence_manifest.json`） · 回弹续算与分段审计（本地 `runs/g4_optional_rebound/base/results.json`）

首轮刚性压板在干压下行阶段 42.500 ms 用尽外步的 8 次二分。末接受态最小 det F 为 0.707，下一段固定压板的预移动触发 CCD。改用上表面受驱的刚性较高压板后，底面可在牛顿迭代中随接触运动，完整干压通过。格栅缝内的向下凸出由真实网格记录，杆体穿透由独立审计判定。首轮拒步日志（本地 `runs/g4_pilots/g4_pilot_press/with_surface_tension/sphipc_cuda/base/20261204T160337Z_5d0fc255/native_raw/squeeze/rejections.csv`） · [分项复现脚本](../../scripts/group4/g4_sponge_pilots.py)

均匀 0.25 ms 的开张力试验在 92.0–92.5 ms 的两个外步实耗 406 秒。同一起始位置、速度与恒定板速，改用八个 0.0625 ms 外步耗时 42.2 秒，段内最小 `det F` 为 0.61983。两条轨迹在 92.5 ms 的液粒与固体节点位置 RMS 差分别为 0.00495 和 0.00399 mm。这段实测决定了正式双臂在 92 ms 加密时间步。检查点来源（本地 `runs/g4_hero_diagnostics/wet_92ms_dt62p5us/source.json`） · 八个接受段的审计（本地 `runs/g4_hero_diagnostics/wet_92ms_dt62p5us/results.json`）

均匀 0.25 ms 的开张力试验跑完 80–100 ms 下压，实耗 10,582 秒，压缩率 62.38%，格栅下水量 260.48 mg，海绵单体 43 个活跃自接触约束。正式分段时钟在同一时刻分别为 62.01%、262.75 mg 和 35 个约束。两条下压路径都通过独立几何审计。均匀步长主臂在进入保压后收口，完整压缩轨迹和来源检查点均已保留。均匀步长对照臂跑满 216 ms，其 144–164 ms 平均液体托力为自重的 98.0%，81 个接受态均无鸭与固体接触，末态鸭靠在槽后斜面。均匀步长压缩审计（本地 `runs/g4_hero/g4_sponge_squeeze/20261204T193452Z_bb2034e3/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/base/20261204T193538Z_68368860/stage_checks/squeeze.json`） · 均匀步长对照的完整 Review（本地 `runs/g4_hero/g4_sponge_squeeze/20261204T193452Z_bb2034e3/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/20261204T193538Z_d1150511/review_seq/sequence_manifest.json`）

</details>

<details>
<summary>补充几何试验 · 抬高接水槽是否能提前浮起</summary>

另从干态起算，把槽底、汇水斜面与鸭一起抬高 3.5 mm，圆杆接触角改为 135°，斜面改为 65°，鸭与槽底仍为 100°。开张力臂在 124 ms 已收到 71.73 mg 水，144 ms 收到 90.04 mg，但鸭质心仅升高 **0.042 mm**。主候选至此已完成双臂全窗，故将这条额外探索保存在 144 ms 的位置、速度检查点。其接受轨迹实际到 144.5 ms，1,337 个接受段的独立回放为 0/0/0。设计参数（本地 `runs/g4_compact_well/design.json`） · 检查点与哈希（本地 `runs/g4_compact_well/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/base/20261204T211414Z_db978cc6/diagnostic_stop.json`） · 前缀审计（本地 `runs/g4_compact_well/g4_sponge_squeeze/with_surface_tension/sphipc_cuda/base/20261204T211414Z_db978cc6/accepted_prefix/audit.json`）

这套几何的关张力臂完成了 216 ms，全程 0/0/0。180–200 ms 的 161 个接受态均无鸭与固体接触，鸭质心至少升高 3.92 mm，姿态倾角为 14.1°–24.7°，平均液体托力为自重的 97.3%。190 ms 的侧面图和整段序列可单独取用。190 ms 鸭侧面（本地 `runs/g4_compact_well/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/20261204T211445Z_599c526d/duck_profile/frame_0190.0ms.png`） · 浮力窗口（本地 `runs/g4_compact_well/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/20261204T211445Z_599c526d/duck_dense_support.json`） · 渲染序列（本地 `runs/g4_compact_well/g4_sponge_squeeze/no_surface_tension/sphipc_cuda/base/20261204T211445Z_599c526d/review_seq/sequence_manifest.json`）

</details>

## 本机复现

从 `C:\Users\powei\SPHandIPC\sphandipc_bench` 运行以下命令。每条标准轨迹保留所有接受态。正式档共有 1,616 个外步，Review 每 4 个外步取一帧，从 0 到 216 ms 共 405 帧。随外步加密，导出间隔依次为 1、0.25、0.5 ms，包含 27、55 ms 和全部阶段边界。

```powershell
.\.venv\Scripts\bench.exe suite verify g4_sponge_squeeze
.\.venv\Scripts\bench.exe suite run g4_sponge_squeeze
.\.venv\Scripts\bench.exe preview $run
.\.venv\Scripts\bench.exe export-review $run --stride 4 --with-tets
.\.venv\Scripts\python.exe scripts/group4/g4_sponge_verify_review.py $run
.\.venv\Scripts\bench.exe compare $suite --all-keyframe-views --detail-time-s .100
```

这里的 `$suite` 是第二条命令输出的目录，`$run` 是其中一臂的运行目录。`suite run` 可从零复算相同的阶段序列。本次归档的比较通过 `--runs` 指定两份完整轨迹，并与新生成的已核验套件逐字段比对。标准轨迹和 Review 都使用 SI 米、Y 轴向上。PLY 带原始粒子 ID、速度和密度。速度取该接受段位移除以实际步长，初帧取给定初速度，初始密度缺测记为 NaN。OBJ 按实体和涂层分组并引用同目录的 MTL。VTU 保留 P1 四面体及逐单元的 `det_F`。[逐帧导出复核](../../scripts/group4/g4_sponge_verify_review.py) · [接触与液体托力复核](../../scripts/group4/g4_sponge_contacts.py) · [鸭头湿润复核](../../scripts/group4/g4_sponge_head_wetting.py)

材质图采用 Mitsuba 3.9.1 的 CPU 路径追踪与 PyMCubes 0.1.6。流体以粒子位置和代表体积重建等值面，稀疏喷溅保留较窄的平滑核。透视图将前侧斜面和槽唇设为透明观察窗，实体表面直接取接受态三角形。全景与水线组图各自使用固定相机。单张鸭侧面图以质心和鸭喙取景，世界竖直方向保持朝上。Blender 与 Houdini 可直接读 Review，并按运行目录中 `rain_pore_tracers.csv` 的粒子 ID 为挤出水着色。[材质渲染脚本](../../scripts/group4/g4_sponge_render.py) · [排液来源复核](../../scripts/group4/g4_sponge_drainage.py)

