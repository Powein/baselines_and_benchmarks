# Group 2 · 中尺度液冠、绕球射流、双射流与水钟

> 本报告保留液冠 10.5 ms、水钟 26.88 ms 的旧工况。现行套件分别为 84 ms 和 67.2 ms，水钟还改变了流出域。见[协议变更](../guides/benchmarks.md#实验协议与历史结果)及[新结果](extended_groups.md)。

RTX 4090 上的 **17/17 个 base 臂跑满了各自的物理窗**，原生求解合计 **102.68 分钟**。液冠的脱离池水分量随张力与黏度明显变化，30° 与 130° 绕球臂的末态下部湿润率分别为 96.58% 和 15.30%，双射流标准水形成宽 9.11 mm 的混合液叶。水钟标准水出现穿孔，高张力臂的下缘虽有回拢，完整窗内仍未稳定闭合。[四例影片、图板和定量表](#影像与逐帧数据)

## 物理输入与分辨率

四例共用 Phase 3 收口的水材料。密度 1,000 kg/m³，运动黏度 1.0×10⁻⁶ m²/s，表面张力 0.072 N/m，重力 9.81 m/s²。喷管和靶体固定，液气表面能支撑半径为 3Δx。常规材料下的无量纲数采用入口或落滴名义速度 U、相应直径 D，We_D = ρU²D/γ，Oh_D = ν√(ρ/(γD))，Re_D = UD/ν。Group 1 的结果见 [Phase 3 收口报告](group1_adhesion_cohesion.md)。

| 算例 | 几何与名义速度 | We_D | Oh_D | Re_D | 名义分辨率，base |
|---|---|---:|---:|---:|---|
| 液冠 | 开杯半径 10.5 mm，深 1.8 mm，滴径 4.8 mm，初始底部距池面 0.85 mm，3.2 m/s | 682.7 | 0.001701 | 15,360 | 池深 4.29Δx（实际四层），滴径 11.43Δx，h/D = 0.375 |
| 绕球 | 三级细分固定球，半径 5 mm，射流半径 2.2 mm，1 m/s，发射面距球顶 5 mm | 61.1 | 0.001777 | 4,400 | 赤道连续膜厚 0.484 mm，1.21Δx |
| 双射流 | 两管半径 1.5 mm，各轴到交汇点 6 mm，夹角 56°，1.125 m/s | 52.7 | 0.002152 | 3,375 | 单管直径 8.33Δx，两股水分别保留来源标签 |
| 水钟 | 射流半径 2 mm，1 m/s，靶帽半径 3.5 mm、下倾 58°，杆半径 1 mm，发射面距锥顶 5 mm | 55.6 | 0.001863 | 4,000 | 标准水最大钟径处厚度估计 0.394 mm（1.17Δx），高张力 0.497 mm（1.48Δx） |

| 算例 | 三档 Δx（mm），base / standard / fine | 三档外层 Δt（ms） | 三档外层步数 | 完整物理窗（ms） |
|---|---|---|---|---:|
| 液冠 | 0.420 / 0.300 / 0.210 | 0.125 / 0.0875 / 0.0625 | 84 / 120 / 168 | 10.50 |
| 绕球 | 0.400 / 0.280 / 0.200 | 0.400 / 0.280 / 0.200 | 84 / 120 / 168 | 33.60 |
| 双射流 | 0.360 / 0.270 / 0.216 | 0.320 / 0.240 / 0.192 | 84 / 112 / 140 | 26.88 |
| 水钟 | 0.336 / 0.240 / 0.192 | 0.168 / 0.120 / 0.096 | 160 / 224 / 280 | 26.88 |

绕球和双射流每个外层步跨一个发射层周期 Δx/U。水钟全部臂共用常速射流层周期的一半，1.25 m/s 提速臂的 Δt 也低于层周期。流出盒在轮缘平面以下留 24 mm，两条水平轴各覆盖 ±16 mm，上界位于轮缘以上 15 mm。12 个“套件 × 档位”共 51 份输入通过受控字段核对及原生初态体检。归档时逐档重新生成并体检，51 份输入的 SHA-256 全部与实跑时的核验输入一致。[逐臂核验表](group2_mesoscale/verification.csv)

**液冠。** Cossali 数 $K=\mathrm{We}_D\,\mathrm{Oh}_D^{-0.4}$，标准水为 8,748。低张力 0.024 N/m 时，We_D = 2,048、Oh_D = 0.002946、K = 21,068。高黏度 4×10⁻⁵ m²/s 时，We_D = 682.7、Oh_D = 0.06804、K = 2,000。这里用 K 选择冲击强度，冠高和卫星滴另外从轨迹测量。对所有 γ = 0 的消融臂，We、Oh 及 K 没有有限读数。[Cossali、Coghe 与 Marengo 的湿壁撞滴实验](https://doi.org/10.1007/s003480050073)

**绕球与双射流。** 在赤道处按流量 πa²U = 2πRh_eq U 估算膜厚，假定液膜已全周覆盖且流速等于 U。三档 h_eq/Δx 分别为 1.21、1.73、2.42。双射流的 56° 是两轴全夹角，高张力臂 γ = 0.144 N/m 对应 We_D = 26.4、Oh_D = 0.001521，黏性臂 ν = 4×10⁻⁵ m²/s 对应 We_D = 52.7、Oh_D = 0.08607。Bush–Hasha 实验中的闭合液叶有成对回拢的粗液缘，判断模拟形态还需看正视和侧视影像。[Bush 与 Hasha 的碰撞层流射流实验](https://doi.org/10.1017/S002211200400967X)

**水钟。** 取 Taylor–Clanet 的等压、忽略重力衰速的悬链线近似，设离靶速度等于 U、出口与靶面相切。特征长度 L = D We_D/16，发射角相对竖直方向为 32°，计入有限靶沿半径 rᵢ 后 R_max = L − (L − rᵢ) cos 32°。连续流量给出 h(R_max) = a²/(2R_max)。高张力 0.144 N/m 臂为 We_D = 27.8、Oh_D = 0.001318。标准水与高张力臂的 R_max 估计分别为 5.079、4.023 mm，standard 档对应 1.64、2.07 层。低张力 0.036 N/m 臂为 We_D = 111.1、Oh_D = 0.002635、h ≈ 0.278 mm（base 0.83 层），提速臂为 We_D = 86.8、Oh_D = 0.001863、h ≈ 0.319 mm（0.95 层）。标准水的 gL/U² ≈ 0.136，离靶速度、重力和实际发射角都可能改变膜厚。这些数值用于布置空间分辨率。[Clanet 的水钟平衡与成形实验，式 4.41–4.42](https://doi.org/10.1017/S0022112000002895)

## 读数口径

每个接受端点都计算探针。窗内峰值遍历全部接受端点，尾窗取最后 20% 物理时间内的等间隔外层端点，每个端点权重相同。环尚未形成或两股水尚未合并时，相应几何量留空。

液冠以粒距 1.65 倍连边，找到含初始池水最多的分量，再取其中初始标签为池水、半径至少为滴半径、高出静水面半粒距的粒子。冠高和冠半径取这些粒子中心的极值并加半粒距。卫星分量要求含有满足同一径向和高度条件的脱离池水。杯外比例按全部液体的中心半径计算。[标准水三视角六时刻图板](group2_mesoscale/g2_droplet_crown_splash/standard_water_views.png)

绕球按三角形面积加权，在每个面上采三个点，以 0.95Δx 邻近液体判湿。上部、赤道、下部分别覆盖极角 0–60°、60–120°、120–180°。湿润延伸角从顶点每 10° 检查一带，连续各带至少 5% 沾湿。双射流选交汇点以下、同时含两个喷口粒子的最大连通分量，宽度沿 Z 轴测，法向 RMS 沿 X 轴测。分块极差加 Δx 定义的最小离散厚度下限为一粒距。

水钟从锥帽表面相接的自由液体中选最大连通分量。每个 Δx 深的水平带划为 24 个方位扇区，至少 18 个扇区有粒子才登记环半径（径向中位数）。收缩比为 1 − 最深合格环半径 / 最宽合格环半径。另记最宽环带的体积等效厚度，即该带 Σ(m/ρ₀) / (2πrΔx)。有孔液膜或积液会影响这项平均值。是否形成持续闭钟还要结合轴切片、最低环位置和尾窗读数。

运行使用 Windows 上的 RTX 4090、驱动 610.88、Release FP64 原生程序 `sphipc_next.exe --backend cuda`，求解器提交 `f0f0111`，可执行文件 SHA-256 为 `d45f0775c4952f58bf415d5e54f0f1b1a808eefdab39375c9bceb0388ee2179e`。墙钟由原生进程启动至退出计量，包含拒步重算。显存为原生跟踪分配峰值，Newton 统计取接受段。独立几何审计顺序为流固穿透 / 固固相交 / 四面体反转，本组固定壁面没有四面体。动态账本从出生与流出事件、初态及末态掩码独立复算质量。另逐端点检查沿喷管轴超出实体后盖投影的活跃粒子，并从流出事件坐标统计越过盒子上表面的粒子。

## CUDA 耗时、显存与独立审计

| base 套件 | 完整臂 | 原生求解合计（分） | 各臂活跃粒子峰值 | 各臂显存峰值（MiB） | Newton 中位数范围 / 全组最高 | 接受段 / 拒步 | 独立审计 |
|---|---:|---:|---:|---:|---:|---:|---|
| 液冠 | 4/4 | 13.05 | 8,255 | 655–1,617 | 7–11 / 21 | 336 / 0 | 0/0/0 |
| 绕球 | 4/4 | 30.92 | 6,017–8,145 | 189–1,339 | 18–46 / 77 | 339 / 3 | 0/0/0 |
| 双射流 | 4/4 | 12.12 | 8,721–9,576 | 282–1,404 | 23–45 / 75 | 338 / 2 | 0/0/0 |
| 水钟 | 5/5 | 46.58 | 8,274–10,299 | 337–1,268 | 8–21 / 78 | 809 / 9 | 0/0/0 |

独立审计覆盖 1,822 个接受段。所有完整臂的质量账本都通过，最大绝对误差 6.06×10⁻¹⁷ kg，以初态加累计注入质量为分母的最大相对误差约为 1.16×10⁻¹³。液体槽位质量恒定。13 个动态发射臂的 `spawn_clearance_failures`、喷管后盖投影内的上游粒子峰值和盒顶流出次数全部为零。17 份完整轨迹均再次测量，指标 CSV 与摘要 JSON 的 SHA-256 逐份复现。旧时钟水钟试跑与额外 standard 档单计。[逐臂成本、质量与发射账本](group2_mesoscale/arms.csv) · [完整窗峰值、终值和尾窗统计](group2_mesoscale/window_metrics.csv) · [测量重放](group2_mesoscale/measurement_replay.csv) · [输入、程序哈希与本地运行路径](group2_mesoscale/run_index.json)

## 液冠、绕球与双射流的完整窗对照

### 液冠

初始有 7,504 个池水粒子和 751 个落滴粒子。标准水的池水冠高从初态到 0.875 ms 均为零，1.00 ms 首次达到 0.643 mm，5.25 ms 达到 3.58 mm。低张力与无张力在 10.50 ms 具有相近冠高，分离出的池水分量数却相差约七倍。高黏度臂在 8.625 ms 达到窗内峰值，随后冠缘回落，末态没有满足探针条件的脱离池水。[液冠六时刻图板](group2_mesoscale/g2_droplet_crown_splash/comparison_keyframes.png)

| 材料 | 窗内最高冠高（mm） | 末态冠高（mm） | 末态冠半径（mm） | 末态杯外比例 | 脱离池水分量 / 粒子数 |
|---|---:|---:|---:|---:|---:|
| 标准水 | 5.29 | 5.29 | 11.42 | 4.40% | 20 / 20 |
| 低张力 | 8.46 | 8.46 | 11.90 | 4.08% | 72 / 240 |
| 无张力 | 8.46 | 8.46 | 11.04 | 4.75% | 505 / 668 |
| 高黏度 | 3.31 | 3.22 | 10.65 | 0.00% | 0 / 0 |

### 绕球

绕球在 33.60 ms 的终态如下。30° 臂在 20.16 ms 已连续润湿到球底，90° 臂到达球底较晚。130° 臂的下方液缘脱离球面，下部仍有少量液体接触。无张力臂的径向水幕从上半球向外散开，整个物理窗内下部湿润面积始终为零。[绕球六时刻图板](group2_mesoscale/g2_stream_over_sphere/comparison_keyframes.png)

| 接触条件 | 上部湿润 | 赤道湿润 | 下部湿润 | 尾窗下部湿润中位数 | 湿润延伸角 | 附着质量（mg） | 竖直反力（mN） |
|---|---:|---:|---:|---:|---:|---:|---:|
| 30° | 97.45% | 99.39% | 96.58% | 96.12% | 180° | 152.64 | −8.35 |
| 90° | 98.16% | 98.38% | 94.37% | 93.60% | 180° | 152.51 | −8.79 |
| 130° | 96.42% | 86.84% | 15.30% | 21.25% | 150° | 109.82 | −8.39 |
| 无张力 | 75.14% | 0.06% | 0.00% | 0.00% | 60° | 23.55 | −6.93 |

### 双射流

双射流在 26.88 ms 的终态如下。标准水的两股来源在交汇点以下形成边缘圆滑的共同液叶，尾窗宽度中位数 9.06 mm。无张力时两股仍在轴心交汇，周边却出现大量分散粒子。下游混合分量占比和正视图能分辨这两种形态。四臂的最小离散厚度均触及测量下限 0.36 mm。[双射流六时刻图板](group2_mesoscale/g2_colliding_jets/comparison_keyframes.png)

| 材料 | 末态液叶宽度（mm） | 尾窗宽度中位数（mm） | 法向 RMS（mm） | 下游混合分量占比 |
|---|---:|---:|---:|---:|
| 标准水 | 9.11 | 9.06 | 0.587 | 100.00% |
| 高张力 | 7.29 | 7.25 | 0.857 | 100.00% |
| 高黏度 | 6.94 | 6.91 | 0.738 | 100.00% |
| 无张力 | 18.98 | 17.51 | 0.529 | 85.38% |

## 水钟的展开与收缩

标准水在共用时钟上完成全窗。16.13 ms 时已出现沿锥帽外缘铺出的液膜，21.50 ms 的轴切片出现间隙，26.88 ms 的侧视可见孔洞与加厚的下缘。此时最深合格环位于轮缘下方 8.55 mm，半径 5.82 mm，覆盖 22/24 个方位扇区。该环也是最宽合格环，末态收缩比为零。其体积等效厚度为 0.824 mm（2.45Δx），包含积聚到下缘的液体，局部膜面仍有撕裂。[标准水侧视、轴切片及斜视六时刻](group2_mesoscale/g2_water_bell/standard_bell_views.png)

| 入口与材料 | 末态最大粒子半径（mm） | 最宽环 / 最深环半径（mm） | 最深环高度（mm） | 末态收缩比 | 尾窗收缩中位数 | 最宽环体积等效厚度（mm） |
|---|---:|---:|---:|---:|---:|---:|
| 标准水 | 6.63 | 5.82 / 5.82 | −8.55 | 0.00% | 0.00% | 0.824 |
| 低张力 | 7.10 | 6.09 / 6.05 | −10.57 | 0.70% | 0.00% | 1.584 |
| 高张力 | 5.38 | 4.35 / 4.12 | −6.21 | 5.45% | 5.87% | 1.639 |
| 无张力 | 11.93 | 9.12 / 9.12 | −9.58 | 0.00% | 0.00% | 0.112 |
| 提速至 1.25 m/s | 8.04 | 6.63 / 6.34 | −13.57 | 4.42% | 1.96% | 1.938 |

无张力时，末态仅 67.66% 的候选自由液体仍属于连接靶帽的最大分量。提速后，最深合格环下降了 13.57 mm，但尾窗收缩比最高只有 9.81%。低张力臂的下缘也出现体积堆积，尾窗收缩中位数为零。[水钟对照曲线](group2_mesoscale/g2_water_bell/comparison_curves.png)

高张力臂的理论厚度为 1.48Δx。轴切片中两侧液缘向下弯曲、局部加厚，26.88 ms 时两侧之间仍有空隙。最深合格环覆盖 23/24 个扇区，半径仍有 4.12 mm。最后 20% 时间内收缩比保持在 4.09%–7.41%，全窗最高值出现在 24.696 ms。该臂在共用时钟上用时 864.13 s，160 个外层步全部一次接受，Newton 中位数 21、最高 48，线搜索占接受步计时的 45.3%。[高张力侧视、轴切片及斜视六时刻](group2_mesoscale/g2_water_bell/high_gamma_views.png)

### 水钟的发射时钟试跑

高张力臂最初用 0.2688 ms 外层步长，每四个常速发射层占五步。20 分钟止损时完成 89/100 个外层步，最后一个端点为 23.9232 ms，独立几何重放 93 段为 0/0/0。Newton 中位数 43、最高 77，四次拒步，已完整写出的 91 条计时记录中线搜索占 54.0%。该端点有 7,071 个活跃粒子，质量重算误差 5.42×10⁻²⁰ kg。重放还核对了下一边界已提交的 98 次出生，净空违规为零。此时最深合格环半径 4.36 mm，收缩比 5.64%。随后整套水钟统一采用每两个外层步发射一层常速射流，保留完整的 26.88 ms 物理窗。[原时钟端点、停机边界与计时记录](group2_mesoscale/water_bell_clock_trial.json)

### 标准水加密对照 · Δx = 0.240 mm

额外跑了一臂标准水，保持相同材料、几何、入口速度和 26.88 ms 目标。20 分钟时完成 180/224 个外层步，可完整复核到 **21.60 ms**，状态为 `partial`。该端点有 19,494 个活跃粒子，账本误差 5.42×10⁻²⁰ kg，后盖上游粒子与盒顶流出均为零。几何轨迹比完整步日志多写出一段，独立审计因此覆盖 181 段至 21.72 ms，结果 0/0/0，也核过下一边界的 219 次出生，净空违规为零。180 条完整步记录的 Newton 中位数 22、最高 50，拒步为零。已完整落盘的 174 条分项计时显示线搜索占 47.2%，已记录显存峰值至少 2,866 MiB。[中止运行的逐项审计与账本](group2_mesoscale/water_bell_standard/accepted_audit.json) · [带实际终点的本地影片](group2_mesoscale/water_bell_standard/preview.mp4) · [六时刻图板](group2_mesoscale/water_bell_standard/keyframes_sheet.png) · [指标曲线](group2_mesoscale/water_bell_standard/curves.png)

两个时钟每 0.84 ms 有一个共同外层端点，可比较 0–21.00 ms 共 26 个时刻。表内厚度取最宽环带体积等效厚度，包含液缘积液。21.60 ms 的加密轴切片上，两侧液膜沿锥帽下弯并在下缘加厚，中间仍开口。此时最宽环 5.156 mm、最深环 5.109 mm，收缩 0.91%，环带等效厚度 1.661 mm。加密档的名义膜厚为 1.64Δx，已观测时段内没有出现稳定闭钟，21.60–26.88 ms 的状态尚无完整步记录。[两档逐时刻对照 CSV](group2_mesoscale/bell_resolution_matched.csv)

| 共同物理时间（ms） | 最宽环半径，base / standard（mm） | 最深环半径，base / standard（mm） | 收缩比，base / standard | 等效环厚 / 各自 Δx，base / standard |
|---:|---:|---:|---:|---:|
| 12.60 | 4.21 / 4.04 | 4.08 / 4.03 | 3.12% / 0.27% | 2.58 / 3.79 |
| 16.80 | 5.03 / 4.72 | 4.99 / 4.72 | 0.93% / 0.00% | 2.73 / 4.83 |
| 21.00 | 5.57 / 5.10 | 5.57 / 5.09 | 0.00% / 0.10% | 2.08 / 6.58 |

## 实测边界观察

- **动态发射。** 按已提交发射层数与几何盘点数复算，13 个动态臂实际送入理论点位的 94.49%–100%。双射流标准水送入 9,576/9,576 个点位，高张力水钟送入 8,274/8,720 个，提速水钟送入 10,299/10,900 个。发射器会跳过净空不足的候选点。已出生粒子的独立净空审计全部通过。无张力绕球排出 2,131 个粒子，同时保持盒顶流出为零。[发射与流出账本](group2_mesoscale/arms.csv)
- **高速撞击。** 3.2 m/s 液冠各臂均无拒步。单粒子大小的脱离分量在无张力时大量出现，标准水的 20 个末态分量也都只有一个满足飞溅判据的池水粒子。粒子计数可分辨材料趋势，当前分辨率无法从这些计数恢复卫星滴直径分布。[液冠指标曲线](group2_mesoscale/g2_droplet_crown_splash/comparison_curves.png)
- **薄膜。** 赤道名义厚度 1.21Δx 的绕球已能区分三种润湿角。锥帽出流在名义 1.17–1.48Δx 时形成连续下弯的区段、孔洞及加厚边缘。尾窗、方位覆盖和轴切片共同给出水钟闭合程度，只看最大半径或环带体积会漏掉局部间隙。[水钟侧视与轴切片影片](group2_mesoscale/g2_water_bell/comparison_side_by_side.mp4)
- **计算预算。** 绕球的三个有张力臂各有一次 Newton 达到上限后的拒步，线搜索占接受步计时的 52.8%–56.5%。最长的绕球接受段为 30.15 s。高张力水钟对外层时钟尤其敏感。Group 3、4 可以沿用逐段成本、拒步及质量重放记录。可变形物体的四面体行列式与自接触仍需在相应算例上验证。[绕球逐步计时](group2_mesoscale/g2_stream_over_sphere/native_diagnostics.csv)

## 影像与逐帧数据

每部并排影片均按 24 fps 编码，在同一物理时刻同步各臂，并使用统一坐标范围。液冠、绕球、双射流各解码出 85 帧，水钟 120 帧，均从零时刻覆盖到完整物理窗终点。液冠图板取 0、1、2.5、4.5、7、10.5 ms，其他三例取六个等分时刻。关键帧之间的显示可插值，曲线与定量表均取接受端点。影片存于本机，仓库保留图板、曲线、定量表、逐步计时、独立审计和影片解码校验。重建轨迹与影片的命令列在下节。

| 算例 | 六时刻图板 | 指标曲线 | 定量表 | 原生计时与审计 | 本地并排影片 | 解码及 SHA-256 |
|---|---|---|---|---|---|---|
| 液冠 | [图板](group2_mesoscale/g2_droplet_crown_splash/comparison_keyframes.png) | [曲线](group2_mesoscale/g2_droplet_crown_splash/comparison_curves.png) | [CSV](group2_mesoscale/g2_droplet_crown_splash/comparison_table.csv) | [逐臂](group2_mesoscale/g2_droplet_crown_splash/native_diagnostics.csv) | [MP4](group2_mesoscale/g2_droplet_crown_splash/comparison_side_by_side.mp4) | [校验](group2_mesoscale/g2_droplet_crown_splash/video_check.json) |
| 绕球 | [图板](group2_mesoscale/g2_stream_over_sphere/comparison_keyframes.png) | [曲线](group2_mesoscale/g2_stream_over_sphere/comparison_curves.png) | [CSV](group2_mesoscale/g2_stream_over_sphere/comparison_table.csv) | [逐臂](group2_mesoscale/g2_stream_over_sphere/native_diagnostics.csv) | [MP4](group2_mesoscale/g2_stream_over_sphere/comparison_side_by_side.mp4) | [校验](group2_mesoscale/g2_stream_over_sphere/video_check.json) |
| 双射流 | [图板](group2_mesoscale/g2_colliding_jets/comparison_keyframes.png) | [曲线](group2_mesoscale/g2_colliding_jets/comparison_curves.png) | [CSV](group2_mesoscale/g2_colliding_jets/comparison_table.csv) | [逐臂](group2_mesoscale/g2_colliding_jets/native_diagnostics.csv) | [MP4](group2_mesoscale/g2_colliding_jets/comparison_side_by_side.mp4) | [校验](group2_mesoscale/g2_colliding_jets/video_check.json) |
| 水钟 | [图板](group2_mesoscale/g2_water_bell/comparison_keyframes.png) | [曲线](group2_mesoscale/g2_water_bell/comparison_curves.png) | [CSV](group2_mesoscale/g2_water_bell/comparison_table.csv) | [逐臂](group2_mesoscale/g2_water_bell/native_diagnostics.csv) | [MP4](group2_mesoscale/g2_water_bell/comparison_side_by_side.mp4) | [校验](group2_mesoscale/g2_water_bell/video_check.json) |

## 复现

以下命令对应[原始运行索引](group2_mesoscale/run_index.json)记录的物理参数版本（基准仓 `1f808d9`、求解器 `f0f0111`）。在当前分支执行会使用新工况。复核旧数据时按索引核对输入与程序指纹。

从基准仓根目录运行，`bench` 来自项目虚拟环境。本次按核心对照优先顺序在一张卡上逐臂 `bench run`，再用 `bench compare` 对照核验套件收集完整臂。下面的 `suite run` 可直接完成同一套输入的求解、审计、测量和并排绘制。某臂触及求解预算后，`suite run` 继续其余臂，清单记录 `partial` 并以非零状态返回。只要各求解器的基准臂完整，图板和影片就收录它们共同跑满的臂，省略项列在比较清单中。

运行期间基准仓分步提交了探针、图板及报告，部分运行元数据因此带有未提交改动标记。运行索引保留逐臂基准版本、已核对的输入哈希和共用求解器二进制哈希。全量 `pytest -q` 通过 58 项。[测试输出](group2_mesoscale/pytest.txt)

```powershell
foreach ($suite in Get-ChildItem suites/g2_*.json) {
    foreach ($tier in 'base', 'standard', 'fine') {
        bench suite verify $suite.FullName --resolution $tier
    }
    bench suite run $suite.FullName --resolution base --solvers sphipc_cuda --timeout-s 1200
}
bench suite run g2_water_bell --resolution standard --arms standard_bell --solvers sphipc_cuda --timeout-s 1200
```

在保有原始轨迹的本机，可按归档清单重绘同一组完整臂。例如水钟使用下列命令。

```powershell
$gallery = (Resolve-Path docs/reports/group2_mesoscale/g2_water_bell).Path
$index = Get-Content (Join-Path $gallery comparison_manifest.json) -Raw | ConvertFrom-Json
$suite = Join-Path $gallery $index.suite
$runs = @($index.runs | ForEach-Object { Join-Path $gallery $_.path })
bench compare $suite --runs @runs --out $gallery
```

对于因达到预算而中止的原生运行，`bench preview <运行目录> --out <预览目录>` 会重放独立审计，并将最后一个完整外层步以前的轨迹放入 `accepted_prefix/`。影片标题及 `playback.json` 同时给出实际终点和原始目标，原运行仍保留 `partial` 状态。[原水钟时钟试跑影片](group2_mesoscale/water_bell_clock_trial/preview.mp4) · [六时刻图板](group2_mesoscale/water_bell_clock_trial/keyframes_sheet.png) · [指标曲线](group2_mesoscale/water_bell_clock_trial/curves.png)
