# 算例总目录、受控消融与外部基线接入契约

> 本页汇总 `sphandipc_bench` 中所有**已实现并可运行**的算例、**规划中**的候选算例，以及面向第三方求解器的公平对照与 `SolverAdapter` 接口契约。日常运行命令与新增算例步骤见 [运行与扩展手册](workflow.md)。6 个低复杂度同行对比新算例与 7 个旧算例窗口延展的详细设计见 [基础与低复杂度对比算例及窗口延展设计规格](low_complexity_benchmark_design.md)。

---

## 新增实验前先查什么

| 要查的问题 | 先看这里 | 可复用的内容 |
|---|---|---|
| 某个现象是否已经出现，哪些尝试没达到预期 | [逐例观察与边界](../reports/dec12.md#哪些画面最能说明问题) · [试算与复跑](../reports/dec12.md#试算与复跑) · [画面与剖面](../reports/dec12_visual.md) | 例如双片只短时接触，薄垫和厚垫反弹趋势不同。先看对应图板、时序与失败记录 |
| 有哪些现成的对照和限制 | [外部基线及湿接触消融](../reports/baseline_evidence.md) · [实验脚本](../../scripts/README.md) | 湿球回弹、双片弯曲、液桥停留、面积与刚度扫描均有独立条件和测量记录。时间步效应留待专项复查 |
| 能否直接重用已有数据 | [协议变更](#实验协议与历史结果) · [正式运行清单](../reports/dec12/runs.csv) · [交付核验与重算](../reports/dec12.md#如何复查) | 按套件、臂、档位和求解器筛选，核对时间窗、输入指纹及程序版本，再由 `run` 定位原始目录 |

只补指标或视角时，复制所需运行到独立工作目录后再执行 [测量与回放](workflow.md)。若输入或协议改变，在新批次中记录与旧实验的差异。试算、未跑完的记录和三档初态检查与正式动力学轨迹分开统计。

## 1. 已实现算例总表（26 个已登记算例，34 个受控套件）

> 粒子规模档位参考单卡 **24 GB RTX 4090**：
> - `base`：快速验证、调参或全窗预览；
> - `standard`：正式对比与消融主力档；
> - `fine`：网格加密收敛确认与论文高密出图。

本轮 13 例的[实跑汇总](../reports/dec12.md)及[画面与几何复核](../reports/dec12_visual.md)给出完整窗口、成本和观察边界。分项报告见[自由面与软基底](../reports/low_complexity_drops.md)、[双片、溃坝与拾取](../reports/low_complexity_soft.md)、[Group 1–3 延窗复测](../reports/extended_groups.md)和[Jeske23 同窗对照](../reports/extended_jeske.md)。下表列出登记时钟，历史报告使用当次实际运行的时钟。三档初态核验只覆盖输入和净空。

### Group 1 · 基础表面张力与润湿机理（6 个已实现）

历史 CUDA 对照、6.05× 提速复测与独立审计见 [Group 1 原始报告](../reports/group1_adhesion_cohesion.md)。毛细管与涂层互换按[现行协议](#实验协议与历史结果)复测。

| ID | 算例名 | 核心物理展示 | 几何与初始条件（SI 基准） | 受控对照臂（`arms`） | 专属定量指标 |
|---|---|---|---|---|---|
| `g1_sessile_drop` | 平面静滴 | 涂层接触角与铺展 | 半径 2 mm 半球，base 粒距 0.25 mm，40 ms | 30°、60°、90°、120°、140° 与 `no_surface_tension` | 高度、足印半径、表观角、Bashforth–Adams 重力修正、最低粒子高度 / 粒距 |
| `g1_capillary_tube` | 毛细升降 | 管内接触角与 Jurin 标度 | 开口杯半径 5.8 mm，水深 6.5 mm，管浸深 5.4 mm，内半径 1.6 / 2.2 / 2.8 mm，320 ms | 内壁 30° / 140° / 90°，ρ = 1,000 kg/m³，γ = 0.070 N/m，外壁与端面 90° | 管内相对外池液位、峰值时刻与回落、近壁减中心高度、净进液量折合柱高、Jurin 高度与比值 |
| `g1_oscillating_drop` | 无壁椭球滴 | 零重力二阶模态 | 等效半径 1.8 mm，初始轴比 1.55，96 ms | 水、双倍张力、40 倍运动黏度、γ = 0 | 轴向与横向半轴、带符号模态、逐周期衰减、Rayleigh–Lamb 周期比、动能与液气势 |
| `g1_cube_to_sphere` | 方块变球 | 零重力表面张力收缩 | 边长 4 mm，base 为 $10^3$ 粒子，36 ms | `standard` / `high_gamma` / `high_viscosity` / `no_surface_tension` | 凸包球度、惯性轴比、中心球机械维里压差、外壳/核心密度、Laplace 压差 |
| `g1_droplet_coalescence` | 双滴合并 | 液颈接触生长与形变 | 两颗半径 1.6 mm 液滴，初始表面间隙 0.504 mm，速度 ±0.08 m/s，40 ms | `water_merge` / `viscous_merge` / `asymmetric_radii` / `no_surface_tension` | 首次连通时刻、单连通液颈等效半径、混合中截面、连通分量、惯性轴比 |
| `g1_coating_swap` | 涂层互换 | 断桥后残液优势侧转移 | 零重力，上板半径 5 mm，初始板距 5 mm，25 ms 压下 1 mm、70 ms 拉开 7 mm、35 ms 保持 | 软/刚上板各自互换 40° / 115°，另有双中性臂 | 末次连桥至首个持续分离端点、逐槽互斥归属、上板残液比例与多数归属翻转 |

---

### Group 2 · 中尺度流体与连续发射/流出（4 个已实现）

液冠使用固定液池，其余三例从空域连续发射并配合实体后盖喷嘴。早期三档输入核验与完整 CUDA 实跑见 [Group 2 原始报告](../reports/group2_mesoscale_fluid.md)。液冠与水钟按[现行协议](#实验协议与历史结果)复测。

| ID | 算例与观测目标 | 几何、速度与时长 | base / standard / fine 粒距（mm） | 受控臂 | 专属定量指标 |
|---|---|---|---|---|---|
| `g2_droplet_crown_splash` | 浅液池冠缘起飞、展开与断滴 | 开杯半径 10.5 mm，水深 1.8 mm，滴半径 2.4 mm，向下 3.2 m/s，84 ms | 0.420 / 0.300 / 0.210 | `standard_water`、`low_gamma`、`no_surface_tension`、`high_viscosity` | 主连通体峰值、冠缘回落、断滴粒团、杯外粒子比例、动能 |
| `g2_stream_over_sphere` | 球面润湿包裹与分离 | 球半径 5 mm，三级细分，射流半径 2.2 mm，1 m/s，盘面距球顶 5 mm，33.6 ms | 0.400 / 0.280 / 0.200 | `hydrophilic_30`、`neutral_90`、`hydrophobic_130`、`no_surface_tension` | 三纬带湿覆率、连续湿润角、附着质量、竖向载荷 |
| `g2_colliding_jets` | 倾斜双射流汇合与液叶 | 双管半径 1.5 mm，夹角 56°，沿轴到交点 6 mm，1.125 m/s，26.88 ms | 0.360 / 0.270 / 0.216 | `standard_water`、`high_gamma`、`no_surface_tension`、`viscous` | 双源共混展宽、局部最小厚度、法向 RMS、角向占据率、下游最大分量占比 |
| `g2_water_bell` | 锥帽液膜扩张与回拢 | 帽半径 3.5 mm，向下 58°，杆半径 1 mm，喷口半径 2 mm，距顶点 5 mm，1 m/s，67.2 ms，底界 −78 mm | 0.336 / 0.240 / 0.192 | `standard_bell`、`low_gamma`、`high_gamma_closed`、`no_surface_tension`、`speed_sweep`（1.25 m/s） | 连通液膜半径、下缘环半径及高度、收缩比、回流抵轴与底界距离 |

---

### Group 3 · 软体湿接触与连续几何审计（8 个已实现）

当前三个档位全部采用 P1；早期 14 条正式 CUDA 轨迹和历史诊断见 [Group 3 正式报告](../reports/group3_soft_wet_ipc.md)。

| ID | 算例名 | 核心物理展示 | 实际几何与材料配置（SI） | 受控对照臂（`arms`） | 专属定量指标 |
|---|---|---|---|---|---|
| `g3_armadillo_water_jet` | 斜射流冲击软体 Armadillo | 亲水包裹拖拽 vs 疏水弹开，复杂软体受力挠度与 0/0/0 审计 | `stanford_armadillo`（高 20 mm，足底固定 2 mm，`E=3.6 kPa`，$\nu=0.38$，base 用 5,183 P1 四面体）+ 直径 3.2 mm、长 12 mm 有限水柱以 1.3 m/s 斜冲右肩，32 ms | `hydrophilic`（30°）、`hydrophobic`（135°）、`no_surface_tension`、`rigid_armadillo`、`dry_gravity`（另配 `_p1` 套件） | 耳/躯干最大位移、湿面积、近壁水量、峰值轴向拖力、总流体冲量与最小 $\det F$ |
| `g3_armadillo_dip_lift` | 倒置软体 Armadillo 浸提挂滴 | 复杂凹凸盔甲与细指尖的出水断桥、残液滞留与黏度影响 | 倒置 `stanford_armadillo`（高 20 mm，背部夹持，`E=2.6 kPa`）浸入 22 × 16 mm 液池（深 6.4 mm），静置 8 ms 后以 0.18 m/s 提升 28.8 mm 再排液至 200 ms | `hydrophilic_water`（30°）、`hydrophobic`（135°）、`hydrophilic_viscous`（40× 黏度）、`dry_motion`、`rigid_lift`（另配 `_p1` 套件） | 首次全身离液时刻、最后观测断桥时刻、带出量、残液量、指端挂液、尖端下垂 |
| `g3_wet_soft_balls_collision` | 包膜软球高速对撞 | 碰撞后回弹、液桥回拉和自由分离 | 两颗半径 3 mm 软球（标准档共 6,144 直边 P1 四面体，`E=3.2 kPa`）包覆 0.75 mm 液膜（22,820 粒），相对速度 1.5 m/s，150 ms | `thin_liquid`（0.01 Pa·s）、`thick_liquid`（1.0 Pa·s）、`dry`、`no_wetting`（90°） | 峰值压缩率、表皮间隙、断桥区间、相对分离速度、桥质量与自由恢复系数 |
| `g3_elastocapillary_clumping` | 顶夹双片 | 局部液桥驱动弯曲与片间接触 | 长 10.667 mm、厚 0.8 mm、气隙 2.4 mm，100 ms | 30°、135°、γ = 0、干态、全固定 | 自由边最小距离、合拢角、原生活跃 IPC 项、桥质量 |
| `g3_dam_baffle` | 溃坝冲击挡板 | 宏观柔性响应及微尺度挂液 | 80 mm 水柱、45 mm 板，400 ms。微尺度版全部长度缩至 1/8，160 ms | 宏观 γ = 0，柔顺、大步长、低密度、刚板。另用 `g3_dam_baffle_wet` 比较 30°、135°、γ = 0 | 板顶挠度、回弹、近壁与高处液量、底隙穿越 |
| `g3_wet_pickup` | 湿沾拾取 | 压合、拉升、悬吊或脱离 | 自由软块 2.4 × 1.6 × 2.4 mm，柱形液滴，100 ms | 亲水、疏水、γ = 0、高黏、干态 | 质心抬升、轴向应变、上板载荷、断桥区间和互斥液量 |
| `g3_heavy_floater` | 重球浮沉 | 润湿对液面托举的影响 | 直径 3.2 mm、密度 1,450 kg/m³，池深 4.8 mm，中性池底 120 ms。另测疏水池底 200 ms | 140°、30°、γ = 0 | 球心与最低点、浸深、弯月面高差、竖向反力、尾窗判据 |
| `g3_drop_impact` | 液滴撞干板 | 同网格刚柔基底上的铺展和回缩 | 水滴半径 1.5 mm，入速 0.55 m/s，厚 7.2 mm 弹性垫，72 ms | 刚板 150°、30°、90°、γ = 0，软垫 150° | 铺展比、最近表面距离、离板速度、质心高度、基底挠度 |

---

### Group 4 · 极端大变形与高自接触展示算例（2 个已实现）

| ID | 算例名 | 核心物理展示 | 实际几何与规模 | 受控对照臂（`arms`） | 专属定量指标与报告 |
|---|---|---|---|---|---|
| `g4_sponge_squeeze` | 开孔海绵挤水与自由浮鸭（V1 基线） | 降雨吸水、压板剧烈压缩与孔壁自接触、穿过圆杆排液、抬板回弹与自由鸭浮起 | 程序化连通 P1 海绵（6 个贯通柄，4,922 单元）、1 只自由 P1 红鸭、7 根圆杆、顶面受驱高刚度 FEM 压板与敞口斜槽；base 3,672 粒，216 ms | `with_surface_tension`（0.072 N/m）vs `no_surface_tension`（0 N/m） | 孔内储水、格栅下与槽内液量、压缩率、海绵自接触数、鸭质心抬升与倾角。[套件](../../suites/g4_sponge_squeeze.json) · [V1 报告](../reports/group4_sponge_squeeze_v1.md) |
| `g4_sponge_squeeze_v2` | 封闭玻璃腔双鸭海绵压榨（V2 展示版） | 7.2 万粒纯水亲水储水、正交焊接网挂珠排液、74% 压缩与 97% 回弹、两只柔软亲水红鸭沾湿与自由浮起 | 92 mm 带透明玻璃前壁立方腔、52 mm 圆柱集水槽、11 × 11 焊接网、40 亏格连通 P1 海绵、两只自由软亲水红鸭（18 kPa、400 kg/m³）；72,416 粒 / 21,009 四面体，336 ms | `with_surface_tension`（0.072 N/m）vs `no_surface_tension`（0 N/m） | 孔内含水、网底连续挂水与断滴、双鸭头背挂水、软体受击形变、离底间隙与倾角。[套件](../../suites/g4_sponge_squeeze_v2.json) · [V2 报告](../reports/group4_sponge_squeeze_v2.md) |

---

### 外部基线对齐与冒烟算例（6 个已实现）

- **Jeske 2023 对照族**（`cases/g2_jeske23/`，配合 `plugins/splishsplash` 使用）：`jeske_sessile_calibration`、`jeske_covered_sphere`、`jeske_fluid_chain`、`jeske_water_bell`、`jeske_water_bell_deep`。详见 [基线搭建](../reports/baseline_jeske23_setup.md)、[双向物性对齐](../reports/baseline_jeske23_alignment.md) 与 [长窗对照研究](../reports/baseline_jeske23_long_window.md)。
- **框架冒烟算例**：`smoke_drop`（[cases/smoke_drop.json](../../cases/smoke_drop.json)、[suites/smoke.json](../../suites/smoke.json)）。

---

### 实验协议与历史结果

算例 ID 标识物理问题。引用一条结果时同时记录套件、臂、分辨率、求解器、运行编号和 `case_sha256`。[12 月 12 日逐臂清单](../reports/dec12/runs.csv)可按这些字段定位输入。以往的报告保留当时的数值和命令，复跑旧结果优先使用原批次的 `case_bundle/`、对应程序和逐臂指纹。仅凭分支名或算例 ID 无法还原开发中的输入。

| 算例 | 旧协议 | 12 月 12 日协议 | 复核要点 |
|---|---|---|---|
| `g1_coating_swap` | 1 g，130 ms | 零重力，130 ms | 行程相同，排液条件不同。不能用同一个时长替代重力设置 |
| `g1_capillary_tube` | 60 ms | 320 ms | base 保留初始粒位，standard 和 fine 更新近壁距离查询 |
| `g2_droplet_crown_splash` | 10.5 ms | 84 ms | 扩展观察范围。42 ms 为试算 |
| `g2_water_bell` | 26.88 ms，底界 −24 mm | 67.2 ms，底界 −78 mm | 发射窗、槽位和流出域一起变化 |
| `g3_wet_soft_balls_collision` | 18 ms | 150 ms | 60 ms 为试算。分离事件要核对后续是否重连 |

以上五例在基准仓 `d731fc2` 中可查看更新前的 P1 构造器。当前分支用 `--window-s` 截取的是**新协议的时间前缀**，保留其几何、重力、发射与流出设置。旧版和新版的对照范围见[延窗与涂层复测](../reports/extended_groups.md)。三档初态通过仅说明输入和初始净空通过核验。

### 对撞射流延窗套件

`jeske_chain_extended` 复用 `jeske_fluid_chain` 的 `extended` 臂，正式档为 standard，216 ms，底界 −225 mm。`jeske_bell_extended` 复用 `jeske_water_bell` 的 `extended_high` 臂，正式档为 base，336 ms，底界 −336 mm。两套均用同包的 `jeske23` 和 `sphipc_cuda` 轨迹对拍，原对照入口保留。

## 2. 规划中的 Group 4 候选算例（尚未实现）

以下算例保留为后续扩展候选，尚未在 `cases/` 中登记（运行 `bench case list` 可查看当前所有可运行算例）：

| 候选 ID | 主题 | 设计设想 |
|---|---|---|
| `g4_capillary_origami` | 表面张力折纸（花瓣合拢） | 薄弹性多瓣花瓣中心置亲水液滴，靠表面张力拉起合拢并触发花瓣自接触 IPC |
| `g4_bunny_ear_clumping` | Stanford Bunny 双兔耳毛细吸合 | 使用已登记资产 `stanford_bunny`，躯干与双耳通过 `material_regions` 分区设刚度，观察耳间液桥吸合与自接触 |
| `g4_wet_soft_beads` | 多软体小球湿颗粒团聚 | 24–36 颗柔顺四面体软球混合亲水液体，对比湿团聚与干散落的休止角及多体固固+流固接触 |
| `g4_frog_capture_v2` | 青蛙舌尖捕虫（精修版） | 柔顺舌体/舌尖液膜伸出接触猎物并回拉，对比干弹开、稀滑脱与稠带回保持 |

---

## 3. 图形学基线能力矩阵与 `SolverAdapter` 契约

> 外部基线的具体复现接入方案、内部消融配置、分辨率加密对照与验收清单见 [外部基线复现与受控消融实施方案](baseline_and_ablation_plan.md)。

### 3.1 求解器与外部基线能力对比

#### 已接入的求解器与外部基线

| `solver_id` | 对应方法 / 论文 | 表面张力 | 亲疏水润湿 | 大变形软体 | 无穿透 IPC/CCD | 原生发射/流出 | 粒子残液追踪 | 接入状态 |
|---|---|---|---|---|---|---|---|---|
| `sphipc_cuda` / `sphipc_cpu` | **SPHandIPC（内置）** | ✅（单步变分） | ✅（变形面积，参数 γ, θ） | ✅（三维 FEM P1） | ✅（流固+固固 0/0/0） | ✅ | ✅ | 已内置 |
| `jeske23` | Jeske et al., ACM TOG 43(1), 2023/2024（SIGGRAPH 2024，SPlisHSPlasH） | ✅（隐式内聚） | ✅（刚壁黏附系数） | ❌（刚壁） | ❌ | ✅ | ✅ | 已接入插件并完成实跑 |
| `akinci13` | Akinci et al., ACM TOG 32(6), SIGGRAPH Asia 2013（SPlisHSPlasH） | ✅（显式内聚） | ✅（刚壁黏附） | ❌（刚壁） | ❌ | ✅ | ✅ | 已接入插件并完成实跑 |
| `sticky_ipc` | Fang et al., IEEE TVCG 30(8), 2024，IPC Toolkit 法向黏附子集 | ❌ | ❌ | ✅（P1） | ✅（固固 IPC） | ❌ | ❌ | [双球回弹标定和双片合拢](../reports/baseline_sticky_ipc.md) · [往返静态反力](../reports/baseline_bridge_reference.md) |
| `peridyno_liu26` | Liu et al., ACM SIGGRAPH 2026，PeriDyno 公开 CUDA 自由面分支 | ✅（原生参数） | ❌ | ❌ | ❌ | ❌ | ✅（纯流体） | [两档方块变球，未做 SI 标定](../reports/baseline_peridyno_liu26.md) |
| `probst24_free` | Probst & Teschner，ACM TOG 44(1)，单相自由面分支 | ✅（隐式压力和张力） | ❌ | ❌ | ❌ | ❌ | ✅（纯流体） | [方块变球、步长和球滴压力](../reports/baseline_probst24.md) |
| `qiao26` | Qiao、Wei、Xu，2026 年预印本，独立 CUDA 实现 | ✅（显式成对作用） | ✅（单一固定水平板，指定 θ） | ❌ | ❌（另做独立回放） | ❌ | ✅ | [静滴、阈值与中止复核](../reports/baseline_qiao26.md) |
| `cps_xie23` | Xie et al., ACM TOG 42(4), SIGGRAPH 2023，本地两相 CPS 复现 | ❌ | ❌ | ✅（P1） | ✅（接触代理时间分裂） | ❌ | ✅（无润湿） | [历史核对、双软片与溃坝挡板](../reports/baseline_cps_xie23.md) |

表中能力按当前插件填写。CPS 的固定步、CFL 子步、投影代理和旧方程联合对照分别使用 `cps_xie23`、`cps_xie23_cfl`、`cps_xie23_psd`、`cps_joint_control`。其中最后一项只用于隔离时间分裂。插件的两个独立套件为 [双软片](../../plugins/cps/suites/cps_bridge.json) 和 [溃坝挡板](../../plugins/cps/suites/cps_dam.json)，复用已有算例，运行时传 JSON 路径。挡板原始代理的两条中止轨迹单独归档。

#### 独立物理参考与上游场景

1. [Willett、Bagheri 与轴对称液桥](../reports/baseline_bridge_reference.md)使用公开测量点和固定球间隙的实跑反力作参照。仅比较满足模型假设的吸引力与断桥距离，不生成碰撞求解器 ID。
2. [Fei 等的 libWetCloth](../reports/baseline_wetcloth_fei18.md)使用作者的薄布离散与液体表示，在其原场景内配对比较。其储液量与体积实体表面的挂液量定义不同。

各组共同观测量、推荐对照和适用范围见[论文对比证据表](../reports/baseline_evidence.md)。[湿接触消融](../reports/baseline_evidence.md#湿接触消融)复用双片输入扫描杨氏模量与接触角，另用两个小型 CPU 试验核查润湿功和表面力的时间离散。

#### 其他高相关文献（用于论文讨论与差异化对比，暂不纳入实跑基线）

| 对应方法 / 论文 | 表面张力与润湿 | 固体与耦合特征 | 几何无穿透保证 | 暂不实跑原因 |
|---|---|---|---|---|
| Sun et al., IEEE TVCG 32(7), 2026（arXiv:2505.12539） | ✅ 欧拉 level-set 表面张力（无参数化涂层 θ） | 低维薄壳与细杆单步优化 | ✅ 隐式液面-壳/杆屏障（非体积四面体） | 无官方公开代码且面向低维壳杆 |
| Ruan et al. (SIGGRAPH 2021) / Liu et al. (SIGGRAPH Asia 2022) | ✅ 显式薄液膜 / 网格水平集三相接触线与接触角 | Ruan21 刚体；Liu22 含弹性体与毛细折纸 | ❌ 无流固/固固 IPC 防自穿 | 无官方公开代码，欧拉+接触线网格体系 |
| Böttcher et al. (SIGGRAPH Asia 2025, TOG) / Li et al. (SIGGRAPH Asia 2025, PEC) | ✅ 多孔介质内部毛细吸附 / REV 润湿 | 粒子弹性（含饱和软化/膨胀） | ❌ 允许流固粒子重叠渗透 | 物理范式不同（多孔连续介质渗流 vs 不可渗透显式孔壁） |
| Li et al., SIGGRAPH 2024（Dynamic Duo FEM-MPM） / BFEMP (CMAME 2022) | ❌ 无表面张力与亲疏水润湿 | FEM + MPM（IMEX 时间分裂） | ✅ IPC 接触屏障 | 无表面张力/润湿，已有 CPS 与内部 γ=0 对标 |
| Xu et al., ACM TOG 2026（Dynamic Capillary Bonds） | ✅ 颗粒间动态毛细键 | 沙-水-气颗粒混合物（非连续 FEM 软体） | ❌ 无 FEM/IPC | in press 无公开代码且面向颗粒沙土 |

> **公平对照原则**：
> 1. 若某外部基线不具备某项物理能力（例如无流体粒子或无显式密度场），须在 `capabilities()` 中声明为 `false`，汇总表显示 `N/A`，不得以 `0` 冒充。
> 2. 若某外部基线仅支持 P1 四面体，应在 `run_meta.json` 中注明使用等价 P1 网格，并在主方法中补跑同网格 P1 对照臂。
> 3. 只要外部基线导出 `standard_trajectory/`，即可使用统一口径复查几何穿透与四面体正向性。

### 3.2 `SolverAdapter` 接口契约

内置 CPU/CUDA 适配器位于 `src/sphbench/adapters/`，外部包通过 `sphbench.adapters` entry point 注册（完整示例见 [运行与扩展手册](workflow.md#接入外部求解器)）：

```python
class SolverAdapter(ABC):
    solver_id: str

    @abstractmethod
    def capabilities(self) -> dict:
        """返回固定 schema 的能力声明 dict，用于自动校验兼容性与 N/A 标记。"""

    @abstractmethod
    def check_available(self) -> dict:
        """返回版本与硬件元数据，依赖缺失时抛出具体异常。"""

    @abstractmethod
    def prepare_input(self, case_bundle_dir: Path, native_work_dir: Path) -> None:
        """将标准 Benchmark IR v2 转换为目标求解器原生输入（不篡改物理参数）。"""

    @abstractmethod
    def run(self, case_bundle_dir: Path, native_work_dir: Path, run_dir: Path, *, timeout_s: float | None = None):
        """执行求解，采集墙钟、峰值显存/内存、退出码与原生日志写入 native_raw/ 与 cost.json。"""

    @abstractmethod
    def export_standard_trajectory(self, case_bundle_dir: Path, native_work_dir: Path, run_dir: Path) -> Path:
        """逐帧写入 standard_trajectory/（含 t_s、x 及可选 v、rho、active_fluid）。"""

    def run_audit(self, case_bundle_dir: Path, native_work_dir: Path, run_dir: Path) -> dict:
        """默认检查线性碰撞四面体端点 det F；原生适配器覆写为全接受段独立 CCD 与连续定向回放。"""
```
