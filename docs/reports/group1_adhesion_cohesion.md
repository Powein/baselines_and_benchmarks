# Group 1 · 基础表面张力与润湿机理 CUDA 对照（历史基线）

> 本报告使用 1 g 涂层互换和 60 ms 毛细管。12 月 3 日收口复测对应基准仓 `c47db9a`、求解器 `f0f0111`。现行默认值已改为零重力互换和 320 ms 毛细管，见[协议变更](../guides/benchmarks.md#实验协议与历史结果)及[新结果](extended_groups.md)。

**5 个套件、18 个正式 base 臂全部跑满 36–130 ms，0 次超时。** 与 Phase 2R-1 的相同输入相比，原生求解合计从 **274.71 分钟降至 45.41 分钟（6.05×）**，17 个臂提速。拒步从 **182 降至 2**。22 个原生阶段、2,328 个接受段的独立轨迹审计均为流固穿透 0、固固相交 0、四面体反转 0。所有臂的活跃液体质量漂移和单粒子质量变化均为零。[Phase 2R-1 原报告](../archive/phase2r1_group1_baseline.md) · [18 臂完整数值](group1_adhesion_cohesion/arms.csv) · [墙钟对照图](group1_adhesion_cohesion/wall_time.png)

原材料配合新切线消除了四个验收角度的静滴拒步。30° 静滴完成 40 ms 用时 **98.53 → 6.34 分钟**，105 → 0 次拒步，末态表观角仍为 **15.02°**，比重力修正参考低 **12.03°**。零张力静滴从 39.50 s 回退到 128.64 s。软板互换的物理结果也有差异，亲水上板的末态转移率从历史 **100% 降至 34.88%**，多数液体留在下板。

## 材料与求解器的选择

同一 FP64 CPU 程序先测 S90，再恢复 Phase 2R-1 的材料。两种材料都能用带符号 Hessian 压低 Newton 轮数。S90 的常规、双倍张力自由滴在 36 ms 的中心维里压差为 −35.83、−36.75 Pa，30° / 60° 的最低粒子中心仅离板 0.145 / 0.142 个粒距，140° 则高达 0.835 个粒距。恢复原材料后，两支自由滴压差为 +41.15、+77.69 Pa，均零拒步、Newton 中位数均为 5。30°、60°、90°、140° 静滴在 40 ms 全窗的拒步总数从历史 120 次降至 0，Newton 中位数依次为 10、6、6、6。30° 冷启动至 3.2 ms 的中位数为 13.5，零拒步。两轮后冻结原材料，液气支撑为 3 Δx、互斥截断为 0.80 Δx、亏缺死区为 0、平滑量为 0.05、面积系数为 4.67。[逐臂 CPU 门控与干态对照](../archive/phase3_cpu_convergence.md)

压力、互斥、液气和润湿保留正负曲率。粒子对的几何块只占一跳邻接，外函数保留为低秩因子。润湿在各子三角形质心积分。质量移位从零或上次衰减值起步，块失去正定性、PCG 负曲率、真残差超限或方向不能下降时升高移位重解，接受后衰减。沿用 80 轮上限、位移修正和逐节点物理梯度的 10⁻⁵ m/s 双判据。固定态梯度、Hessian 作用的相对有限差分误差上界分别为 9.35×10⁻¹⁰、4.72×10⁻¹⁰。干态 P1 / P2 的接受坐标与末态位置、速度逐字节吻合。[固定态验算](../archive/phase3_signed/fixed_checks.csv) · [干态验算](../archive/phase3_signed/dry.json)

## CUDA 回归与冒烟

最终版本在设备上构造一跳几何块、带符号因子和块对角，计算真残差，软体主块走稀疏提取。完整主机镜像留在显式冻结诊断路径。RTX 4090、GNU 16.2、FP64 Release 与 cuDSS 配置下，含 PaperAudit 的全量 CTest 为 **42/42**（72.79 s），基准仓全量 pytest 为 **48/48**（36.16 s）。生产二进制来自 `70f3a3e`，SHA-256 为 `2255e8d9e767bca3ee0e64e7b3b68db3511b8d7e01165e1f7ef10c77342d7d82`，正式测量使用干净的基准仓 `e1d9293`。[构建与回归参数](group1_adhesion_cohesion/qualification.json) · [CTest](group1_adhesion_cohesion/ctest.txt) · [pytest](group1_adhesion_cohesion/pytest.txt)

首版完整窗冒烟出现自由滴退化，历史 69.31 s，本轮首版 165.11 s。暂停全套后，将冻结的流体黏性一跳块留在设备上组装并复用 CUDA 内存池。相同八帧交错测得，稀疏组装从 1.22–1.26 s 降到 0.014–0.015 s，端到端从 4.75–5.09 s 降到 2.11–2.28 s，Newton 中位数均为 7.5。最终版再次跑满两个冒烟窗，自由滴为 20.31 s、30° 静滴为 380.11 s，两臂均零拒步、独立审计 0/0/0。自由滴随后在干净的基准仓复跑计入正式表，30° 这次干净冒烟直接计入正式表。[四次完整窗冒烟](group1_adhesion_cohesion/smokes.csv)

同一 30° 初态推进 0.32 ms 的 CUPTI 实测中，旧版与终版分别完成 127、34 个线性方向。设备到主机传输从 2.807 GB 降至 72.0 MB，折合每个方向 22.10 → 2.12 MB。`sort_long_factors` 累计 2,136 → 0.312 ms，`collect_columns` 为 1,622 → 13.2 ms，`advance_pcg` 为 4,278 → 168.7 ms。这些是剖析窗口内的核函数累计时间。生产墙钟取自下表的普通运行。[逐事件 CUPTI 数据](group1_adhesion_cohesion/cupti.csv) · [输入与剖析程序指纹](group1_adhesion_cohesion/cupti_inputs.json)

## 18 臂的耗时、迭代和显存

历史与本轮均取各臂全部原生进程的墙钟，含拒步重算、状态读写，多阶段求和。20 分钟保护还覆盖输入准备、轨迹转换、审计与测量，此口径 18 臂合计 **46.77 分钟**，最慢为 `g1_capillary_tube/water_like` 的 9.16 分钟。每臂 12 份初始数组与历史逐字节一致，共 216 份配对，毛细管初始填充也在其中。[输入预检](group1_adhesion_cohesion/controlled_inputs.json) · [逐臂运行索引](group1_adhesion_cohesion/run_index.json)

Newton 按接受段计，PCG 按返回方向的全部成功线性求解计（含后来拒掉的 Newton 尝试、零右端），表中均给中位数和最大值。Newton 接受段累计 60,058 → 18,210 轮，PCG 按上述口径累计 8,297,062 → 1,854,827 轮。表内显存是原生分配跟踪峰值，最高从 1,414.4 升至 1,864.1 MiB。另以 0.5 s 间隔采样的整卡峰值为 3,922 MiB，含驱动、显示与内存池保留。[含历史中位数、迭代总数和整卡采样的 CSV](group1_adhesion_cohesion/arms.csv)

| 算例 / 臂 | 历史 s | 本轮 s | 加速 | Newton 中位 / 最大 | PCG 中位 / 最大 | 拒步 旧 → 新 | 设备峰值 MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 静滴 / 30° | 5911.5 | 380.1 | 15.55× | 9 / 33 | 126 / 296 | 105 → 0 | 202.5 |
| 静滴 / 60° | 1681.0 | 114.9 | 14.63× | 6 / 35 | 111 / 270 | 7 → 0 | 200.5 |
| 静滴 / 90° | 358.4 | 63.8 | 5.62× | 6 / 34 | 109 / 249 | 2 → 0 | 173.6 |
| 静滴 / 120° | 578.5 | 104.9 | 5.51× | 6 / 33 | 107.5 / 285 | 2 → 0 | 184.8 |
| 静滴 / 140° | 508.0 | 69.4 | 7.32× | 6 / 69 | 100 / 298 | 6 → 0 | 187.3 |
| 静滴 / `no_surface_tension` | 39.5 | 128.6 | 0.31× | 8 / 17 | 44 / 238 | 0 → 0 | 73.0 |
| 毛细管 / `water_like` | 1647.4 | 543.7 | 3.03× | 11 / 24 | 97 / 291 | 3 → 0 | 1864.1 |
| 毛细管 / `mercury_like` | 1208.1 | 537.7 | 2.25× | 12 / 19 | 96 / 279 | 2 → 0 | 1823.3 |
| 自由滴 / `standard` | 69.3 | 12.9 | 5.36× | 5 / 11 | 54 / 171 | 0 → 0 | 117.5 |
| 自由滴 / `high_gamma` | 98.6 | 12.9 | 7.67× | 5 / 12 | 54 / 140 | 0 → 0 | 126.6 |
| 自由滴 / `high_viscosity` | 48.5 | 10.7 | 4.54× | 4 / 10 | 48 / 68 | 0 → 0 | 135.3 |
| 自由滴 / `no_surface_tension` | 3.9 | 2.8 | 1.42× | 1 / 1 | 0 / 0 | 0 → 0 | 29.8 |
| 双滴合并 / `water_merge` | 493.3 | 27.8 | 17.74× | 8 / 75 | 100 / 275 | 9 → 0 | 204.2 |
| 双滴合并 / `viscous_merge` | 298.9 | 15.0 | 19.89× | 5 / 17 | 92 / 200 | 4 → 0 | 196.6 |
| 双滴合并 / `asymmetric_radii` | 249.2 | 24.1 | 10.35× | 8 / 46 | 101 / 292 | 12 → 1 | 135.9 |
| 双滴合并 / `no_surface_tension` | 20.1 | 6.5 | 3.11× | 7 / 9 | 25 / 84 | 0 → 0 | 48.5 |
| 涂层互换 / `soft_wettable_lower` | 1525.1 | 221.0 | 6.90× | 10 / 35 | 161 / 298 | 14 → 0 | 154.1 |
| 涂层互换 / `soft_wettable_upper` | 1743.5 | 447.7 | 3.89× | 11 / 48 | 178.5 / 300 | 16 → 1 | 143.1 |

两次拒步均触及 Newton 迭代上限。不等半径双滴发生在初始 0–0.32 ms，亲水上板发生在保持段的 7–8 ms（全局 102–103 ms），拆半后均完成。对每个解出的方向重新作用原始带符号 Hessian，分别记录加移位与未加移位的真相对残差。实际求解的 (H + λM)d = −g 的最大真相对残差为 9.99996e-05，容差为 10⁻⁴。λ > 0 时移位项会进入未移位方程的余量，后者全批最大为 107.6。Newton 接受仍检查原能量的逐节点梯度。[逐臂移位、重试与两列残差](group1_adhesion_cohesion/arms.csv)

零张力静滴的 Newton 中位数为 8，与历史相同。其接受段几何检查从 0.020 s 升至 92.98 s，方向 CCD 命中由 0 增至 31 次。单是 12.80–13.12 ms 这一段，几何就耗用 22.53 s、方向命中 8 次。30° 静滴也有 58 次方向命中，几何累计 204.98 s。两臂接受轨迹的弦段命中均为零。[逐臂分项耗时与 CCD 计数](group1_adhesion_cohesion/cost_categories.csv)

## 完整窗的物理读数

- **静滴，40 ms。** Young 角为 30°、60°、90°、120°、140° 时，末态表观角依次为 15.02°、52.08°、79.92°、108.25°、128.17°，最低粒心高度依次为 0.218、0.230、0.271、0.390、0.459 Δx。60° 比历史 47.68° 更接近重力修正参考 55.60°。30° 仍显著过度铺展，液滴仅高 0.528 mm（2.11 个粒距），Bashforth–Adams 参考为 0.835 mm、27.05°。零张力臂的末态表观角为 11.57°。[各涂层及理论参考](group1_adhesion_cohesion/g1_sessile_drop/comparison_table.md)
- **毛细管，60 ms。** 保留原来的平液面和管内初始填充。亲水 / 疏水的管内减外池液位分别为 +4.806 / −4.430 mm，达到 Jurin 预测的 85.55% / 89.14%，历史为 +4.795 / −4.480 mm。近壁减中心高度为 +0.821 / −0.327 mm，末态管内质量为 131.19 / 10.81 mg。两个中管臂给出了方向相反的弯月面。[液位、质量与理论标度](group1_adhesion_cohesion/g1_capillary_tube/comparison_table.md)
- **自由滴，36 ms。** 常规和双倍张力臂的末态球度为 0.99695 / 0.99824，中心机械压差为 +39.85 / +86.65 Pa，历史为 +39.17 / +80.08 Pa。张力翻倍使本轮压差成为 2.17 倍，两值仍低于 Laplace 的 58.03 / 116.06 Pa。常规臂外壳 / 核心密度比为 1.00167。零张力臂保持初始方块球度 0.8060，压差为零。[球度与分项维里压力](group1_adhesion_cohesion/g1_cube_to_sphere/comparison_table.md)
- **双滴合并，40 ms。** 常规水在 0.96 ms 首次连通，末态颈半径 1.879 mm（历史 1.872 mm），惯性轴比 1.206。高黏度臂在 1.28 ms 首次连通，末态轴比 1.053。不等半径臂最终也只剩一个液团。零张力臂短暂连通后碎裂，末态从历史 41 个分量、最大分量占 94.67% 变为 43 个、92.54%。[连通性与液颈曲线](group1_adhesion_cohesion/g1_droplet_coalescence/comparison_curves.png)

- **软板涂层互换，130 ms。** 把亲水面从下板换到上板，末态上板质量占比从 0% 升至 34.88%。最后跨接到首次持续分离的端点，亲水下板为 25–26 ms，亲水上板为 98–99 ms，历史分别为 25.5–26 和 71–72 ms。亲水上板在保持段断成两个液团，下板保有 478 粒、21.59 mg，上板保有 256 粒、11.56 mg，连续 33 个接受端点都有双侧残滴。历史互换能反转多数液体的归属，本轮两种涂层次序均由下板保有多数。按每一帧的粒子标签重新求和，质量分栏最大差为 7.46×10⁻²⁰ kg。这次全窗对照同时变更润湿求积和切线，断桥差异的各自贡献仍待分项测定。[两种涂层的定量表](group1_adhesion_cohesion/g1_coating_swap/comparison_table.md) · [逐粒归属复算](group1_adhesion_cohesion/coating_mass_check.csv)

## 加密抽检与本地回放

另以亲水毛细管的 standard 档从平液面推进两个原生外层步，21,316 个液体粒子（base 为 7,052），物理窗 0–0.50 ms，原生墙钟 21.34 s。跟踪显存峰值 **4,723.4 MiB**，整卡采样峰值 **5,810 MiB**，Newton 中位数 19.5、拒步 0。独立审计 0/0/0，质量漂移为零。这个短窗只覆盖起步阶段，60 ms 末态物理读数来自前述 base 全窗。[高粒子数输入、真残差与实测峰值](group1_adhesion_cohesion/high_resolution.json)

五段并排影片使用各套件共享的相机范围与物理时钟，逐段完整解码核验，均为 120 帧、24 fps。MP4 与原始轨迹保存在本机，图板、曲线、表格、影片散列及 88 份逐阶段原生诊断 CSV 随报告归档。[原生文件 SHA-256](group1_adhesion_cohesion/native_csv_sha256.csv)

| 套件 | 六时刻关键帧 | 指标曲线 | 定量表 | 本地并排影片 | 逐阶段诊断 |
| --- | --- | --- | --- | --- | --- |
| 静滴 | [图板](group1_adhesion_cohesion/g1_sessile_drop/comparison_keyframes.png) | [曲线](group1_adhesion_cohesion/g1_sessile_drop/comparison_curves.png) | [表](group1_adhesion_cohesion/g1_sessile_drop/comparison_table.md) · [CSV](group1_adhesion_cohesion/g1_sessile_drop/comparison_table.csv) | [MP4](group1_adhesion_cohesion/g1_sessile_drop/comparison_side_by_side.mp4) | [CSV](group1_adhesion_cohesion/g1_sessile_drop/native_diagnostics.csv) |
| 毛细管 | [图板](group1_adhesion_cohesion/g1_capillary_tube/comparison_keyframes.png) | [曲线](group1_adhesion_cohesion/g1_capillary_tube/comparison_curves.png) | [表](group1_adhesion_cohesion/g1_capillary_tube/comparison_table.md) · [CSV](group1_adhesion_cohesion/g1_capillary_tube/comparison_table.csv) | [MP4](group1_adhesion_cohesion/g1_capillary_tube/comparison_side_by_side.mp4) | [CSV](group1_adhesion_cohesion/g1_capillary_tube/native_diagnostics.csv) |
| 自由滴 | [图板](group1_adhesion_cohesion/g1_cube_to_sphere/comparison_keyframes.png) | [曲线](group1_adhesion_cohesion/g1_cube_to_sphere/comparison_curves.png) | [表](group1_adhesion_cohesion/g1_cube_to_sphere/comparison_table.md) · [CSV](group1_adhesion_cohesion/g1_cube_to_sphere/comparison_table.csv) | [MP4](group1_adhesion_cohesion/g1_cube_to_sphere/comparison_side_by_side.mp4) | [CSV](group1_adhesion_cohesion/g1_cube_to_sphere/native_diagnostics.csv) |
| 双滴合并 | [图板](group1_adhesion_cohesion/g1_droplet_coalescence/comparison_keyframes.png) | [曲线](group1_adhesion_cohesion/g1_droplet_coalescence/comparison_curves.png) | [表](group1_adhesion_cohesion/g1_droplet_coalescence/comparison_table.md) · [CSV](group1_adhesion_cohesion/g1_droplet_coalescence/comparison_table.csv) | [MP4](group1_adhesion_cohesion/g1_droplet_coalescence/comparison_side_by_side.mp4) | [CSV](group1_adhesion_cohesion/g1_droplet_coalescence/native_diagnostics.csv) |
| 涂层互换 | [图板](group1_adhesion_cohesion/g1_coating_swap/comparison_keyframes.png) | [曲线](group1_adhesion_cohesion/g1_coating_swap/comparison_curves.png) | [表](group1_adhesion_cohesion/g1_coating_swap/comparison_table.md) · [CSV](group1_adhesion_cohesion/g1_coating_swap/comparison_table.csv) | [MP4](group1_adhesion_cohesion/g1_coating_swap/comparison_side_by_side.mp4) | [CSV](group1_adhesion_cohesion/g1_coating_swap/native_diagnostics.csv) |

## Phase 3 收口复测 · 2026-12-03

RTX 4090 上，**18 臂原生求解合计从 45.41 降至 26.92 分钟，节省 40.7%**。对照为本报告的 `70f3a3e`，收口版为 `f0f0111`。基准仓 `c47db9a` 逐臂重放同一输入，216 份初始数组的 SHA-256 全部吻合。表中墙钟包含拒步重算并按阶段求和，几何耗时取接受步的 `joint_timing.csv`。[18 臂逐项对照与运行目录](group1_adhesion_cohesion/closeout/arms.csv)

| 代表臂 | 原生墙钟 s，前 → 后 | 接受步几何 s，前 → 后 | 末态读数，前 → 后 |
| --- | ---: | ---: | --- |
| 静滴 / 零张力 | 128.64 → 26.50 | 92.975 → 0.145 | 表观角 11.57° → 11.57° |
| 静滴 / 30° | 380.11 → 106.27 | 204.983 → 0.200 | 表观角 15.02° → 15.11° |
| 静滴 / 60° | 114.92 → 69.59 | 24.183 → 0.034 | 表观角 52.08° → 50.78° |
| 静滴 / 120° | 104.94 → 50.02 | 33.223 → 0.015 | 表观角 108.25° → 110.60° |
| 涂层 / 亲水下板 | 221.03 → 113.23 | 36.533 → 2.726 | 上板占比 0% → 0% |
| 涂层 / 亲水上板 | 447.66 → 163.50 | 22.096 → 3.782 | 上板占比 34.88% → 35.01% |
| 毛细管 / `water_like` | 543.69 → 425.83 | 42.791 → 4.761 | 液位差 +4.806 → +4.803 mm |

**方向 CCD。** Newton 试探使用 10,000 次 Tight Inclusion 迭代预算和 0.8 保守缩放，可提前返回较短的安全步长，极小碰撞时间走库内复查。零张力与 30° 静滴分别命中 38、64 次，单个接受步的几何耗时峰值分别从 22.53、37.35 秒降至 **39.2、16.8 毫秒**。接受弦段使用 `0.1 × ccd_tol`、1,000 万次预算和 1.0 缩放，检查包含端点。

**亲水上板。** 在 0–3 ms 压合窗，优化前的主机计时把 9.30 秒归入 `other_s`，其中 9.12 秒落在当前线性化结束到 CUDA 算子准备完毕之间。失败重解及方向管理计入 `linear_s`，用时 0.43 秒。CUPTI 定位到异步组装壁面曲率的 `signed_wall`。改为一个 warp 分担一个粒子的壁面采样后，该核累计从 11.62 降至 0.89 秒（176 → 174 次调用），同期算子准备与等待降至 0.57 秒。130 ms 全窗的 `other_s` 从 **222.05 降至 21.38 秒**，接受步总耗时从 423.15 降至 156.06 秒。移位重试为 1,791 → 1,628 次，两轮全窗记录的固体主块分解次数均为零。末态上板粒子从 256 增至 257，总数 734。[主机计时、CUPTI 与逐粒归属复核](group1_adhesion_cohesion/closeout/qualification.json)

**回归。** 22 个原生阶段、2,329 个接受段的独立审计为流固穿透 0、固固相交 0、四面体反转 0。所有臂的活跃液体质量漂移与单粒子质量变化均为零。全批拒步从 2 增至 3 次，120° 静滴首步一次，不等半径双滴前两步各一次，均触及原 Newton 上限后拆半完成。生产移位方程的最大真相对残差为 9.99994×10⁻⁵。未移位方程的最大读数从 107.6 升至 383.7，出现在零张力静滴 `step_id=40` 的移位方向（λ = 2.184）。

冻结对拍直接提取润湿项，避免零润湿样例中两次液气 Hessian 累加相减的舍入误差。四个冻结系统代回原方程的残差均低于 8×10⁻¹²。干态 P1 / P2 各八段的接受坐标、末态位置和速度与存档逐字节吻合。含 PaperAudit、`solver_parameters` 的 CTest 42/42，pytest 48/48。[CTest](group1_adhesion_cohesion/closeout/ctest.txt) · [pytest](group1_adhesion_cohesion/closeout/pytest.txt)

五个套件的完整读数见 [静滴](group1_adhesion_cohesion/closeout/g1_sessile_drop.csv) · [涂层互换](group1_adhesion_cohesion/closeout/g1_coating_swap.csv) · [毛细管](group1_adhesion_cohesion/closeout/g1_capillary_tube.csv) · [自由滴](group1_adhesion_cohesion/closeout/g1_cube_to_sphere.csv) · [双滴合并](group1_adhesion_cohesion/closeout/g1_droplet_coalescence.csv)。
