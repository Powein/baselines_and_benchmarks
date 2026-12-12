# Group 3 · 湿软体碰撞、浸提与连续几何审计

> 本报告保留原实验的离散方式与读数。现行软体全部采用 P1，包膜软球默认时长已由 18 ms 延至 150 ms，见[协议变更](../guides/benchmarks.md#实验协议与历史结果)及[新结果](extended_groups.md)。

RTX 4090 上跑满了 **14 条正式对照轨迹**，逐段审计结果为 **0/0/0**。base 射流末帧的近壁水量在 30° 和 135° 涂层上分别为 **48.25 mg 和 2.78 mg**。背夹浸提在 200 ms 的残液分别为 **148.48 mg 和 2.048 mg**。标准干球最大压缩 **35.47%**、自由恢复系数 **0.696**。22,820 粒子的稀膜球在 18 ms 仍由液桥连接并继续分开，稠膜球已重新接近。两个 Armadillo 的标准 P2/P0 湿态遇到原生牛顿推进瓶颈，完整对照图板使用 base。

## 射流的冲击、受力与润湿

五臂均跑满 32 ms，使用 base 的 5,183 个 P1 四面体和 1,828 个外表面三角形。各湿态臂有 1,980 个液粒，等质量、等初速。各臂独立重放结果均为 0/0/0。读数取真实接受端点，末帧近壁水量的统计范围为 1.25Δx。[五臂关键帧](group3_soft_wet_ipc/g3_armadillo_water_jet/comparison_keyframes.png) · [32 ms 三视角近景](group3_soft_wet_ipc/g3_armadillo_water_jet/comparison_detail.png) · [亲水时序三视角](group3_soft_wet_ipc/g3_armadillo_water_jet/hydrophilic_views.png) · [曲线](group3_soft_wet_ipc/g3_armadillo_water_jet/comparison_curves.png) · [同钟视频](group3_soft_wet_ipc/g3_armadillo_water_jet/comparison_side_by_side.mp4) · [逐臂原值](group3_soft_wet_ipc/g3_armadillo_water_jet/comparison_table.csv)

| 臂 | 耳 / 躯干最大位移 mm | 末帧湿面积 | 末帧近壁水 mg | 峰值轴向拖力 mN | 末帧轴向冲量 mN·s | 段内最小 det F | 墙钟 s / 显存 MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| 30° | 7.24 / 7.12 | 25.40% | 48.25 | 7.85 | 0.08850 | 0.4021 | 827 / 346 |
| 135° | 5.36 / 5.48 | 1.60% | 2.78 | 6.56 | 0.04938 | 0.4403 | 607 / 318 |
| 无张力 | 5.18 / 5.48 | 0.39% | 0.54 | 7.43 | 0.05233 | 0.4373 | 298 / 89 |
| 30° 刚体 | 0 / 0 | 26.28% | 51.13 | 13.84 | 0.09854 | 1.0000 | 975 / 350 |
| 干态自重 | 3.25 / 3.34 | 0 | 0 | 0 | 0 | 0.4941 | 39.5 / 3.3 |

20 mm 高的模型在单独自重下，32 ms 时耳区位移已达 3.25 mm。加入同一水柱后，亲水与疏水臂的该读数分别增加 3.99、2.10 mm。入射早期两臂的耳位移接近，主水柱通过后，亲水流沿身侧留膜，疏水流大部离开靶体。32 ms 时近壁水分别占入射水量的 50.0% 和 2.88%。无张力臂保留的水仅占 0.56%。相机固定在靶区，质量与冲量计入跑出画幅的液粒。射流时序图板的 3、7 ms 落在公共外步之间，图形按相邻接受端点显示插值。32 ms 三视角近景和视频各帧均取真实外步。21 帧亲水 Review（本地 `runs/g3_base/g3_armadillo_water_jet/20261204T045408Z_59964bb9/g3_armadillo_water_jet/hydrophilic/sphipc_cuda/base/20261204T045409Z_884141c4/review_seq/sequence_manifest.json`）

## 浸提的出水、断桥与挂液

背部夹持的各臂共享 200 ms 时钟。168 ms 停止提拉，200 ms 读排液末态。湿态使用 3,722 个液粒、5,183 个 P1 四面体及含槽壁的 1,838 个外表面三角形。表中净空为当帧最低固面到初始池面的有符号高度。[五臂关键帧](group3_soft_wet_ipc/g3_armadillo_dip_lift/comparison_keyframes.png) · [200 ms 三视角近景](group3_soft_wet_ipc/g3_armadillo_dip_lift/comparison_detail.png) · [挂液与下垂曲线](group3_soft_wet_ipc/g3_armadillo_dip_lift/comparison_curves.png) · [五臂同钟视频](group3_soft_wet_ipc/g3_armadillo_dip_lift/comparison_side_by_side.mp4) · [逐臂原值](group3_soft_wet_ipc/g3_armadillo_dip_lift/comparison_table.csv)

| 臂 | 首次全身离液 ms | 最后观测断桥 ms | 168 ms 带出量 mg | 200 ms 残液 mg | 末帧净空 mm | 峰值尖端下垂 mm | 段内最小 det F | 墙钟 s / 显存 MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 30° 水 | 117 | 127 | 148.480 | 148.480 | 22.36 | 18.27 | 0.3982 | 2,242 / 897 |
| 135° 水 | 66 | 67 | 2.048 | 2.048 | 23.76 | 14.92 | 0.4744 | 808 / 859 |
| 30° 黏液 | 121 | 136 | 171.008 | 171.008 | 20.37 | 19.29 | 0.3814 | 2,003 / 883 |
| 干态 | 65 | 无液体 | 0 | 0 | 23.39 | 17.95 | 0.3773 | 182 / 3.3 |
| 30° 刚体 | 40 | 108 | 86.528 | 86.528 | 23.90 | 0 | 1.0000 | 670 / 889 |

亲水清水的末帧挂液有三个独立分量，最大一个为 146.944 mg，指端近壁水为 70.656 mg。相同液体和驱动下，接触角从 30° 调至 135° 后，全身离液提前 51 ms，末帧残液减至原来的 1/72.5。疏水臂末帧有四个与固面相接的单粒分量，每个 0.512 mg，其中指端近壁水为 1.024 mg。这个档位能给出质量读数，单粒分量的滴形低于空间分辨率。[亲水臂多视角](group3_soft_wet_ipc/g3_armadillo_dip_lift/hydrophilic_views.png) · [疏水臂多视角](group3_soft_wet_ipc/g3_armadillo_dip_lift/hydrophobic_views.png) · 亲疏水同钟视频（本地 `runs/g3_core_compare/g3_armadillo_dip_lift/comparison_side_by_side.mp4`） · 41 帧亲水 Review（本地 `runs/g3_withdrawal/single/g3_armadillo_dip_lift/hydrophilic_water/sphipc_cuda/base/20261204T054803Z_29408cce/review_seq/sequence_manifest.json`）

30° 涂层的液体运动黏度提高 40 倍后，断桥延后 9 ms，残液增加 22.528 mg（15.2%）。末帧最大挂滴为 170.496 mg，指端近壁水为 81.408 mg。停提后的尖端下垂从清水的 5.26 mm 增至 7.95 mm。干态也出现 17.95 mm 的瞬态下垂，湿臂与干臂的差异包含液体负载和对固体运动的阻尼。

## 软球的压缩、回弹与液桥

标准档湿态初始液粒 22,820 个。四个臂共用相同几何与初速，正式套件使用 6,144 个直边 P1 四面体。它们同时定义材料形变、碰撞细分和 Review 体网格。最初的 P2 宏元及其直边细分的证书差异另有逐臂复现。[四臂关键帧](group3_soft_wet_ipc/g3_wet_soft_balls_collision/comparison_keyframes.png) · [18 ms 三视角与中心剖面](group3_soft_wet_ipc/g3_wet_soft_balls_collision/comparison_detail.png) · [压缩与液桥曲线](group3_soft_wet_ipc/g3_wet_soft_balls_collision/comparison_curves.png) · [四臂同钟视频](group3_soft_wet_ipc/g3_wet_soft_balls_collision/comparison_side_by_side.mp4) · [逐臂原值](group3_soft_wet_ipc/g3_wet_soft_balls_collision/comparison_table.csv) · [P2 诊断](#p2-宏元与直边子元的证书)

| 臂 | 峰值压缩 @ 时刻 | 最小球心距 mm | 18 ms 表皮轴向间隙 mm | 18 ms 相对速度 m/s | 18 ms 局部桥质量 mg | 自由恢复系数 | 段内最小 det F | 墙钟 s / 显存 MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 干态 | 35.47% @ 5.4 ms | 3.151 | 9.501 | +1.045 | 0 | 0.696 | 0.6114 | 162 / 4.1 |
| 稀膜 | 32.56% @ 5.6 ms | 3.331 | 3.560 | +0.422 | 56.96 | 仍有桥 | 0.6526 | 3,388 / 4,356 |
| 稠膜 | 37.52% @ 5.2 ms | 4.081 | 0.555 | −0.081 | 19.39 | 仍有桥 | 0.7161 | 388 / 4,137 |
| 90° 中性稀膜 | 32.02% @ 5.6 ms | 3.321 | 3.935 | +0.495 | 58.19 | 仍有桥 | 0.6495 | 2,803 / 3,967 |

干球出现自由分离。稀膜球在回弹后拉出 3.56 mm 的表皮间隙，结束时球心仍以 0.422 m/s 分开。稠膜球一度以 0.507 m/s 分开，18 ms 时已转为接近，间隙缩至 0.555 mm。相同稀膜改用 90° 中性表面后，末帧间隙增加到 3.935 mm，仍有液桥。三条湿态轨迹的液桥都持续到末帧，稀膜、稠膜、90° 对照的桥寿命观测下界分别为 17.3、17.2、17.4 ms。自由恢复系数要求先观测到断桥与自由分离。[干球多视角](group3_soft_wet_ipc/g3_wet_soft_balls_collision/dry_views.png) · [稀膜剖面时序](group3_soft_wet_ipc/g3_wet_soft_balls_collision/thin_views.png) · [稠膜剖面时序](group3_soft_wet_ipc/g3_wet_soft_balls_collision/thick_views.png)

18 ms 的斜视图可见稀膜沿撞击面径向铺展成薄片，中心剖面仍有连接两球的液体。稠膜则大部分保留在球面周围。局部桥质量的轴向积分范围随两球内极点移动。末帧稀膜的积分长度更大，其中包含 56.96 mg 液体。稠膜的积分区较短，含 19.39 mg，同时产生更强的回弹抑制。两套带体网格的序列可在同一时刻直接检查界面及截面。19 帧稀膜 Review（本地 `runs/g3_ball_linear/single/g3_wet_soft_balls_collision/thin_liquid/sphipc_cuda/standard/20261204T061925Z_5b3135da/review_seq/sequence_manifest.json`） · 24 帧稠膜 Review（本地 `runs/g3_ball_linear/single/g3_wet_soft_balls_collision/thick_liquid/sphipc_cuda/standard/20261204T061924Z_1d27407e/review_seq/sequence_manifest.json`）

## 物理尺度与受控输入

三例共用 Phase 3 的密度核、表面能、固液交换与 IPC 材料。液体密度 1,000 kg/m³，除无张力消融外表面张力为 0.072 N/m。固体密度 1,050 kg/m³，泊松比 0.38。标准档 Armadillo 采用 P2/P0，正式双球将同一套二次节点与八分子元作为 P1 体网格。各臂使用同一机位、驱动与外层物理时钟，真实接受子段允许分化。

| 算例 | 标准档初始活跃液粒 | 粒距 / 外步 | 有限元宏元 / 碰撞四面体 / 外表面三角形 | 设计完整窗 |
|---|---:|---|---|---:|
| 斜射流 | 19,320 | 0.170 mm / 0.250 ms | 13,799 / 110,392 / 12,432 | 32 ms |
| 倒置浸提 | 17,380，干态 0 | 0.470 mm / 0.200 ms | 13,799 / 110,392 / 12,442，含槽壁 10 面 | 200 ms |
| 双球 | 22,820，干态 0 | 0.215 mm / 0.200 ms | 6,144 / 6,144 / 1,536 | 18 ms |

Armadillo 的 base 和标准网格分别有 1,332、21,362 个固体节点，标准双球每球有 729 个节点。完整射流的 base 粒距为 0.36 mm，水柱直径横跨 8.9 个粒距，标准档为 18.8 个。完整浸提的 base 粒距为 0.80 mm，初始水深横跨 8 个粒距，标准档为 13.6 个。两组 Armadillo 的定量差异只在已跑满的分辨率上得到验证。双球的完整对照达到预定的高粒子规模。

**射流。** 水柱直径 3.2 mm，长 12 mm，以 1.3 m/s 沿 (−0.6, −0.8, 0) 斜冲右肩与手臂。底部 2 mm 足节点固定。动压 845 Pa，相对 3.6 kPa 杨氏模量为 0.235。直径上 We = 75.1、Re = 4,160。柱长对应供液时间 9.23 ms，半径对应毛细时间 √(ρa³/γ) = 7.54 ms。后续观察时间覆盖了约三个这样的毛细时间。30° / 135° 两臂仅改变目标表面角度。有限水柱从初帧起全部活跃，射流冲量可由全体液粒的动量变化同重力冲量平衡得到。

标准网格右臂在 X = 5.5 mm 的闭截面垂直厚度为 2.62 mm。X = 3.5 与 7.5 mm 处的截面包围盒中心相距约 6.5 mm，跨厚比约 2.5。水柱质量 96.51 mg，软体质量 602.25 mg。入射轴向动量约 0.125 mN·s，决定了可用冲量的尺度。挠度还包含自重和足部约束的贡献。

**浸提。** 将 20 mm 高的模型绕 Z 轴转 180°。夹具握持液面上方的背部，参考夹持盒为 X = ±2 mm、Y = 7.5–10.5 mm、Z = −7 至 −3.4 mm，base / standard 分别固定 30 / 793 个节点。开口水槽内宽 22 × 16 mm，初始自由液面高 6.4 mm，最低点浸深 4.9 mm。静置 8 ms，随后以 0.18 m/s 提升 28.8 mm，再停留 32 ms。毛细长度 2.71 mm，按 1 mm 的局部特征计算 Bo = 0.136。水和黏液的 Ca = μU/γ 分别为 0.0025、0.10。重力应力尺度 ρₛgH/E = 0.079，E = 2.6 kPa。30° 水为基线，135° 水只改接触角，30° 黏液只改运动黏度至 4×10⁻⁵ m²/s。干态移去全部水，刚体对照驱动同一网格的全部节点。

**对撞。** 两球半径 3 mm，各以 0.75 m/s 沿 X 相向运动，忽略飞行期间的重力。相对入射速度 1.50 m/s，E = 3.2 kPa。按单球速度计算 ρₛU²/E = 0.185，按 √(E/ρₛ) 估算直径弹性时间为 3.44 ms。球心初距 8.5 mm，膜厚 0.75 mm 或 3.49 个标准粒距。稀膜、稠膜的动力黏度分别为 0.01、1.0 Pa·s，按膜厚计算 Oh = 0.043、4.30。湿态流体初速与所属球相同。无润湿臂保留稀膜和液气张力，将固面角度设为 90°，使固液能差为零。干球臂移除水膜，其总运动质量随之减少。

**网格与势垒。** 标准 Armadillo 的最小碰撞面高 21.40 µm，四面体 mean ratio 最小值 / P05 为 0.0583 / 0.4707。双球对应 250.08 µm、0.1710 / 0.2040。标称 dhat 均为 0.30Δx。原生 material 模型再用参考面高的一半限制固固激活距离，射流、浸提、软球软体基线的有效值分别为 10.70、10.70、64.50 µm。三者基线初始最小流固净空分别为 0.939、0.245、0.158 mm。标准档所有 14 臂的原生初态自由接触力与接触能均为零。

三个主套件在 base、standard、fine 的 42 份构包均通过 `bench suite verify`。另有 4 份标准粒距的 Armadillo P1 输入、4 份双球 P2 诊断输入通过同样的核验。浸提液池用网格边长归一化后计算粒子至小三角面的有符号净空，标准档相对最初试投剔除了 12 个边界格点。每份输入均记录域指纹和实际体检值。[三档及补充输入核验表](group3_soft_wet_ipc/verification.csv)

## 轨迹读数

探针逐接受端点使用活跃液粒和当帧变形三角面。射流湿面积按面内三点求积及当前面积加权，判湿半径 Δx。近壁质量采用到三角形的欧氏距离 ≤ 1.25Δx。沿来流方向的总流体冲量由液体初末动量与重力计算。耳区取参考 Y > 18.5 mm 且 |X| < 3.5 mm，躯干取 Y 在 9–14 mm 且 |X| < 3 mm，报告相对夹具的最大节点位移。

浸提的抬高液量先截取高出初始液面一个粒距的液体，再累加其中与模型相接的分量。只有模型最低点高出液面一个粒距，才登记全身带出液量。在液面下一粒距的液体中占质量最大的连通分量代表主液池。湿固面仍连到主池时记为有桥，断开后各固面相接分量的完整质量之和为全身残液。再次入水时液桥观测中断。局部挂液可更早测量，要求整个液体分量高于初始液面，且至少一个高出液面一粒距的粒子贴近固面。记录其总质量、个数和最大单滴质量。近壁液量按最近参考面的 |X| 是否达到 6 mm 分为指端与中央两区。尖端下垂量扣除了夹具平移。base 浸提的一个液粒为 0.512 mg。

双球压缩量为两球各自轴向宽度相对参考宽度缩短比例的平均值。连通图以 1.65Δx 为邻距。接触过两面后，只有球心质量加权相对速度转正、投影间隙大于 Δx 且没有共用液体分量时，才取首次自由分离速度与入射速度之比。桥质量仅计两内极点轴向区间（两端各延伸半个粒距）及半径 R 圆柱内同时连到两球的液体。桥在最后一帧仍存在时，桥寿命只获得观测下界。

## 运行、审计与复查

14 条正式轨迹共有 **1,825 个接受段**，原生独立重放覆盖全部接受段。下面的最小值取整个接受时间段。三组均使用闭合的预置液体，11 条湿态轨迹的活跃总质量漂移均为零，原生质量账本最大绝对残差为 **3.33 × 10⁻¹⁷ kg**。

| 完整套件 | 臂数 | 审计段 | 流固 CCD 命中 | 固固 CCD 命中 | 连续四面体翻转失败 | 段内最小 det F |
|---|---:|---:|---:|---:|---:|---:|
| 斜射流 base | 5 | 418 | 0 | 0 | 0 | 0.40212 |
| 浸提 base | 5 | 1,005 | 0 | 0 | 0 | 0.37733 |
| 双球 standard | 4 | 402 | 0 | 0 | 0 | 0.61136 |

射流、浸提和双球的并排视频分别有 81、120、91 帧，均为 24 fps。视频帧物理时刻与各臂已保存的外步端点逐一核对。末帧三视角近景采用统一坐标、尺度和取景范围。代表性 Review 中的每个 VTU 都检查了单元数与正的端点 det F。

`windows.csv` 逐条登记目标时长、真实末帧、接受段、拒步、审计覆盖、最小 det F、质量误差和设备分配峰值。`final_input=True` 表示完整输入哈希匹配最终登记版本。诊断短窗和用于选行程的旧窗口也保留各自的原始路径及状态。每个对比目录的 `comparison_manifest.json` 指向经过指纹核对的运行，`playback.json` 给出每帧的 SI 物理时刻。Review 含活跃液粒 PLY、材质 OBJ、带逐单元 det F 的 VTU 和时间清单。[运行与审计表](group3_soft_wet_ipc/windows.csv) · [原始轨迹与 Review 路径](group3_soft_wet_ipc/run_index.json)

报告中的墙钟为各臂实测原生耗时，显存为求解器追踪的设备分配峰值。部分臂同时使用同一张 RTX 4090，耗时受并发负载影响。MP4、原生轨迹和 Review 保留在本机，Git 可收录的结果限于图板、表格、清单及小型诊断文本。全库 `pytest -q` 通过 96 项。已核实 wheel 收录了 3 个构造器、3 个主套件、3 个诊断套件及 Group 3 探针。

以下为原实验的套件入口。旧构造器可查基准仓 `5399d0b`，逐臂输入以[原始运行索引](group3_soft_wet_ipc/run_index.json)为准。在现行 P1 版本中可给软球命令加 `--window-s .018` 单独观察前 18 ms。短窗不恢复历史材料离散或探针版本。

```powershell
.\.venv\Scripts\bench suite run g3_armadillo_water_jet --resolution base --solvers sphipc_cuda
.\.venv\Scripts\bench suite run g3_armadillo_dip_lift --resolution base --solvers sphipc_cuda
.\.venv\Scripts\bench suite run g3_wet_soft_balls_collision --resolution standard --solvers sphipc_cuda
```

已有轨迹可直接重绘。下面以双球为例从对比清单取相对路径，对稀膜基线重新导出带四面体的 Review。射流和浸提取景时刻分别为 0.032 和 0.200 s。

```powershell
$out = Resolve-Path docs/reports/group3_soft_wet_ipc/g3_wet_soft_balls_collision
$group = Get-Content (Join-Path $out comparison_manifest.json) -Raw | ConvertFrom-Json
$arms = @($group.runs | ForEach-Object { Join-Path $out $_.path })
.\.venv\Scripts\bench compare (Join-Path $out $group.suite) --runs @arms --out $out --all-keyframe-views --detail-time-s .018
.\.venv\Scripts\bench export-review $arms[0] --with-tets --stride 5
```

## 标准 Armadillo 的 CUDA 推进诊断

RTX 4090，Release 双精度 `sphipc_next`，求解器自报提交 `31de0965`，可执行文件 SHA-256 为 `145abf998d4e2e9d3e057e35ed3d549e04f0c112ec381562e7e21cf696172cd9`。时间取原生子进程墙钟，显存取原生设备分配峰值（MiB）。打断的运行可能尚未刷出该计数。

标准亲水射流在单独占用计算卡时推进了 **0.50 / 32 ms**。进程启动至停止为 619.22 s，包含第三个外步的在途计算。前两外步分成 5 个接受段，牛顿次数为 22、17、11、30、14，仅接受段的墙钟合计 148.80 s。另有三次尝试触及 80 次牛顿上限。接受段最小流固间隙从 0.876 降至 0.649 mm，流固及固固 IPC 活跃项始终为零。独立重放覆盖 5/5 个接受段，得到 0/0/0，材料积分点段内最小 det F = 0.99575，直边子元段内最小值 = 0.99275。两种定向认证均通过。此窗止于冲击前。[标准网格冲击前多视角](group3_soft_wet_ipc/jet_p2_preimpact_views.png) · [逐段记录](group3_soft_wet_ipc/jet_p2_prefix_steps.csv) · [拒步原因](group3_soft_wet_ipc/jet_p2_rejections.csv) · [原生宏元证书](group3_soft_wet_ipc/jet_p2_prefix_audit.json) · [原生直边证书](group3_soft_wet_ipc/jet_p2_prefix_linear_cells.json)

同一标准射流固体在干态自重下用 3 轮牛顿、1 个接受段完成首个 0.25 ms，耗时 4.72 s，设备分配峰值 114.69 MiB，段内最小 det F = 0.99811，审计 0/0/0。湿态的成本在流固 IPC 激活前已经出现。干态首步审计（本地 `runs/g3_diagnostics/single/g3_armadillo_water_jet/dry_gravity/sphipc_cuda/standard/20261204T060014Z_a50d3407/audit.json`）

早期足夹浸提在 base 运行 80 ms 后，最低固面仍在池面下 3.38 mm，抬高液量包含与水池连通的部分。背夹的 14.4 mm 行程试验也记录到末次提拉时仍有指尖浸入，亲水清水臂和亲水高黏臂分别为 2.24 和 2.68 mm。这两次物理试投用于确定最终行程。

早期足夹浸提试投使用 17,392 个液粒、0.80 ms 外步。GPU 原生推进预算 240 s 耗尽时接受段数为零。首个整步在 80 轮牛顿后仍有 0.323 m/s 的速度步幅，最后线搜比例 0.0348。该试投保留原构包。[试投拒步记录](group3_soft_wet_ipc/dip_080ms_trial_rejections.csv)

足夹的一外步复测使用修正净空后的 17,380 个液粒。0.20 和 0.10 ms 两次尝试均到达 80 轮上限，速度步幅分别为 1.14 和 0.598 m/s，末次线搜比例分别为 0.0186 和 0.000641。300 s 预算内返回 0 个接受段。第二次试验与其他算例共用 GPU，拒步原因取自求解器自身。[足夹拒步记录](group3_soft_wet_ipc/dip_p2_rejections.csv)

同一足夹输入改用已锁定固体指纹的 `dry_motion`，首个 0.20 ms 外步用一个接受段完成，墙钟 5.63 s，设备分配峰值 114.69 MiB。夹具、重力、弹性单元和时间步相同，复现将收敛困难定位在引入湿液池后的联合步进。现有记录尚不足以将其归因到某个 CUDA 内核。

最终背夹也按同一 0.20 ms 外步做了湿干复测。湿态首步到达 80 轮牛顿上限，速度步幅 0.522 m/s，末次线搜比例 0.00130。300.23 s 内没有接受段。干态用一个接受段推进了 0.20 ms，耗时 5.80 s，显存 112.61 MiB，段内最小 det F 为 0.99695，原生审计 0/0/0。两者均在夹具静止期间。最终 200 ms 规程与本次复测的首外步输入一致。背夹标准湿态的完整窗仍待求解。[背夹拒步记录](group3_soft_wet_ipc/dip_dorsal_p2_rejections.csv) · [最终首步输入同一性](group3_soft_wet_ipc/dip_dorsal_first_step_identity.csv)

补充的 `g3_armadillo_water_jet_p1`、`g3_armadillo_dip_lift_p1` 套件沿用标准资产的 13,799 个宏元，仅使用角节点。对应液体指纹与 P2 各自相同，参考表面的分片平面形状也相同。亲水射流的首个 0.25 ms 外步用了 160.03 s、3 个接受段和 2 次拒步。足夹亲水浸提的首个 0.20 ms 外步用了 69.41 s、1 个接受段和 0 次拒步。两次一阶短窗均完成独立复核，均与其他算例共享 GPU。

下列命令给出射流现象的单外步复现及旧浸提试投的原文件复现。从基准仓根目录执行，完整输入与原生阶段命令均在本地运行目录。

```powershell
.\.venv\Scripts\bench run g3_armadillo_water_jet --resolution standard --arm hydrophilic --window-s .00025 --solver sphipc_cuda --no-preview
.\.venv\Scripts\bench run g3_armadillo_water_jet --resolution standard --arm dry_gravity --window-s .00025 --solver sphipc_cuda --no-preview
.\.venv\Scripts\bench run g3_armadillo_dip_lift --resolution standard --arm hydrophilic_water --window-s .0002 --solver sphipc_cuda --no-preview --timeout-s 300
.\.venv\Scripts\bench run g3_armadillo_dip_lift --resolution standard --arm dry_motion --window-s .0002 --solver sphipc_cuda --no-preview
$trial = Get-ChildItem runs/g3_pilots/single/g3_armadillo_dip_lift/hydrophilic_water/sphipc_cuda/standard -Recurse -Filter case.json |
    Where-Object { (Get-Content $_.FullName -Raw | ConvertFrom-Json).stages[0].dt_s -eq .0008 } |
    Select-Object -First 1
.\.venv\Scripts\bench run $trial.DirectoryName --solver sphipc_cuda --no-preview --timeout-s 240
```

## P2 宏元与直边子元的证书

标准双球先用 768 个 P2/P0 宏元跑满了四条 18 ms 轨迹。原生审计对曲边宏元进行时空正定向认证，两类 CCD 和宏元翻转失败数均为 0。P2 的 `min_segment_det_F` 是四个材料积分点沿时间段的最小值。VTU 及碰撞体剖分使用 6,144 个直边子元。对同一原始位置流以这些线性单元重新执行原生连续认证，得到下表。因此这四条轨迹归入诊断。[逐臂证书、输入指纹与原始日志](group3_soft_wet_ipc/p2_collision_diagnostic.csv)

| P2 试投 | 接受段 | 宏元失败 | 直边子元失败段 | 直边段内最小 det F |
|---|---:|---:|---:|---:|
| 干态 | 94 | 0 | 31 | −1.30610 |
| 稀膜 | 113 | 0 | 38 | −0.75127 |
| 稠膜 | 90 | 0 | 27 | −0.19312 |
| 90° 中性稀膜 | 113 | 0 | 43 | −0.73179 |

最小实测复现只需干球的前 13 个外步（2.6 ms）。宏元认证通过，积分点最小 det F = 0.67090。一个直边接受段失败，单元 2391 在 2.6 ms 的 det F = −0.45966。复现命令的预期结果是审计失败。独立单测另用解析二次剪切验证两种几何确实可给出不同读数，剪切本身的雅可比行列式恒为 1。[10 节点母单元与前后端点坐标](group3_soft_wet_ipc/p2_first_negative_macro.csv) · 原生双重审计报告（本地 `runs/g3_p2_repro/single/g3_wet_soft_balls_collision/p2_dry/sphipc_cuda/standard/20261204T062502Z_f33d2c24/audit.json`） · 14 帧失效单元 Review（本地 `runs/g3_p2_repro/single/g3_wet_soft_balls_collision/p2_dry/sphipc_cuda/standard/20261204T062502Z_f33d2c24/review_seq/sequence_manifest.json`）

```powershell
.\.venv\Scripts\bench run g3_wet_soft_balls_collision --arm p2_dry --resolution standard --window-s .0026 --solver sphipc_cuda --no-preview
```

正式 P1 双球使用同一参考节点、节点质量、初速、表面、直边四面体以及液粒数组，已逐字段比对。改变的是有限元插值与相应的原生定向证书。全程使用原有求解器可执行文件。
