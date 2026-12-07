# Group 4 V2 · 玻璃腔内的海绵挤水与双鸭

两臂均在单张 RTX 4090 上跑满 **336 ms**，原生独立几何审计均为 **0/0/0**，活动液体质量漂移为零。开张力时，海绵中央材料层最大压缩 **74.12%**，末帧收回 **96.66%** 的压缩行程。双鸭自由浮起，末帧头背持续挂水量合计为关张力时的 **29.2 倍**。[130 ms 主图](group4_sponge_squeeze_v2/hero.png) · [双臂材质视频](group4_sponge_squeeze_v2/comparison.mp4) · [湿润特写](group4_sponge_squeeze_v2/wetting.jpg) · [全程曲线](group4_sponge_squeeze_v2/physical_curves.png)

![同一相机下的入孔、压实和回弹末态。上行为纯水，下行为关张力对照](group4_sponge_squeeze_v2/comparison.jpg)

## 从入孔到浮起

| 读数 | 0.072 N/m | 0 N/m |
|---|---:|---:|
| 60 ms 海绵内缩包络含水 | 13.692 g | 9.367 g |
| 网底连续停留至少 4 ms 的峰值水量 | 382.56 mg | 1.37 mg |
| 曾在网底停留至少 4 ms，随后越过 35 mm 高度的累计水量 | 2.292 g | 0.0436 g |
| 190 ms 保压末累计向下越过 35 mm 的水量 | 13.461 g | 19.316 g |
| 336 ms 海绵内缩包络含水 | 2.466 g | 0.269 mg |
| 336 ms 圆池槽唇以下水量 | 10.231 g | 9.024 g |
| 336 ms 大鸭 / 小鸭头背连续挂水至少 4 ms | 125.38 / 87.38 mg | 3.57 / 3.72 mg |
| 最大核心压缩率 / 末态行程恢复率 | 74.12% / 96.66% | 74.33% / 97.41% |

**排液形态。** 纯水在 48 ms 已于多个网孔下形成挂珠，78.5 ms 出现首个独立下落水团。107.75 ms 同时有 4 团，共 275.1 mg。按网孔节距统计网底下方 0.99 mm 处的首次下穿位置，至末帧有 68 个网格各通过至少 6 粒，水量最多的一格占 3.40%。压板接近结束时（104 ms）已有 14.879 g 水在网下。**大量水在压实前就已下穿，保压时以多股液流夹杂大滴为主**。下腔中部同时独立的水团最多 5 个，末帧仍有一股细流，与持续细雨的目标有差距。关张力臂呈密集碎滴，白底板上铺水更广。网底对照（本地 `runs/g4_v2_production/paired_results/materials/screen/screen_keyframes.png`） · 逐网格水量（本地 `runs/g4_v2_production/paired_results/readings/screen_discharge.json`） · [阶段读数](group4_sponge_squeeze_v2/stage_readings.csv)

**变形与回弹。** 跟踪海绵中央半径 20 mm 内同一批上下层材料节点，质量加权层间距从 10.416 mm 压至 136.75 ms 的 2.696 mm，末态回到 10.158 mm。骨架最低点一度低于网丝顶部 7.95 mm。每 2 ms 用原激活距离单独重放海绵表面，132 ms 测得 388 个活跃自接触约束。抬板后孔道重新张开，242 ms 有轻微回弹过冲。材料特写（本地 `runs/g4_v2_production/paired_results/materials/foam/foam_keyframes.png`） · 固定剖面（本地 `runs/g4_v2_production/paired_results/readings/section_center.png`） · 自接触记录（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/with_surface_tension/sphipc_cuda/base/20261205T113724Z_0a5fbacc/sponge_self_contact.csv`）

**红鸭与圆池。** 两臂均从空池开始。纯水在 130.375 ms 首次进入圆槽。受击期间大、小鸭去除刚体运动后的峰值均方根位移为 0.179 和 0.060 mm。276–336 ms 全部 123 个接受态中，两鸭的活跃固体接触数均为零，最小离底间隙为 0.180 和 0.362 mm。按实际子步积分，平均竖直流体力为自重的 101.4% 和 107.4%。末帧离底 1.632 和 0.394 mm，倾角 12.1° 和 19.6°，仍在上下起伏。关张力的小鸭在末段有间歇性固体接触。水池特写（本地 `runs/g4_v2_production/paired_results/materials/pool/pool_keyframes.png`） · 开张力逐态接触（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/with_surface_tension/sphipc_cuda/base/20261205T113724Z_0a5fbacc/duck_solid_contact_276_336ms.csv`） · 关张力逐态接触（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/no_surface_tension/sphipc_cuda/base/20261206T072336Z_a7cce783/duck_solid_contact_276_336ms.csv`） · 浮力与质心动量（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/with_surface_tension/sphipc_cuda/base/20261205T113724Z_0a5fbacc/duck_balance.json`）

**测量口径。** 包络取变形骨架凸包向内半个粒距，包含部分敞开凹部，也可与网下区域重叠。按左右、前后四向射线均命中实际骨架表面复核，末帧两臂分别有 0.846 g 和 0 g 水满足该条件。挂水按同一液粒距朝下网面或鸭头背材料面不超过 1.25 个粒距计，鸭身另要求液粒高于槽唇。挂水读数包含与较大水体相连的水膜。独立水团至少含 6 粒，连通半径为 1.65 个粒距，整个水团须位于高度 22–56.44 mm 且与侧壁、网面和池水分离。[探针](../../src/sphbench/probes_group4.py) · [交叉核验与曲线](../../scripts/group4/g4_sponge_v2_readings.py) · [接触复查](../../scripts/group4/g4_sponge_contacts.py)

## 输入与成本

92 mm 封闭立方腔的 +Z 玻璃参与碰撞。圆池直径 52 mm、深 5.5 mm，网底距池底 57.43 mm。焊接网有 11 × 11 个净宽约 6.67 mm 的开口。连通海绵宽、深、高分别为 63.09、63.51、13.87 mm，表面亏格 40，中央孔隙率 66.7%，杨氏模量 6.2 kPa。双鸭长约 22.2 和 17.5 mm，均为 18 kPa、400 kg/m³ 的自由软体。海绵、网、双鸭、白壁和玻璃的接触角依次为 30°、67°、37°、98°、100°。[初态](group4_sponge_squeeze_v2/initial.png) · [逐件质量与资产哈希](group4_sponge_squeeze_v2/geometry.json) · [孔隙连通性](group4_sponge_squeeze_v2/pore_geometry.json) · [吃水估算](group4_sponge_squeeze_v2/hydrostatics.json)

219 滴共 20.1387 g 水，密度 1,000 kg/m³，粒距 0.66 mm，共 72,416 粒、21,009 个 P1 四面体和 30,490 个碰撞三角形。两臂仅改变 `physics.surface_tension`。降雨至 60 ms，压板接近至 104 ms，130 ms 达到 31.5 mm 行程，保压至 190 ms，抬升 15.6 mm 后于 242 ms 停止，静置至 336 ms。薄 FEM 压板只驱动顶面。14 个阶段用 0.03125–0.5 ms 外步，检查点传递位置和速度。[算例](../../cases/g4_hero_wet_ipc/g4_sponge_squeeze_v2.py) · [网格生成器](../../cases/g4_hero_wet_ipc/_generate_meshes_v2.py) · [套件](../../suites/g4_sponge_squeeze_v2.json) · [CUDA 短窗实测](group4_sponge_squeeze_v2/windows.csv)

| CUDA 单卡串行 | 求解墙钟 | 峰值显存 | 外步 / 接受段 / 拒步 | 流固 CCD / 固固 CCD / 翻转 | 段内最小 det F |
|---|---:|---:|---:|---:|---:|
| 开张力 | 19.63 h | 19.15 GiB | 1,384 / 1,460 / 76 | 0 / 0 / 0 | 0.23117 |
| 关张力 | 15.46 h | 5.67 GiB | 1,384 / 1,449 / 65 | 0 / 0 / 0 | 0.27096 |

两次使用同一份 `sphipc_next.exe`。35.09 小时含拒步重算和原生输出，显存为求解器同时在用的显式设备分配峰值。每一接受段均经独立重放，两臂单粒质量变化和腔外水量峰值均为零，质量账本与输入求和的最大差为 3.66 × 10⁻¹⁵ kg。`pytest -q` 通过 107 项，`bench suite verify g4_sponge_squeeze_v2` 通过。重新生成的两臂输入与正式归档逐文件一致。回归记录（本地 `runs/g4_v2_verified/pytest_completed.log`） · 套件核验（本地 `runs/g4_v2_final_verify/g4_sponge_squeeze_v2/20261207T015454Z_a30b05ca/suite_manifest.json`） · [全精度汇总](group4_sponge_squeeze_v2/comparison_table.csv)

<details>
<summary>几何预检与短窗选型</summary>

两臂初始最小流固间距均为 1.054 mm。原生接触健康检查显示，初始活跃固固约束和自由节点接触力均为零。独立紧压装水试验中，72,416 粒与 41,318 粒的三个 0.0625 ms 外步分别耗时 95.17 和 109.14 s，峰值显存为 12.82 和 7.31 GiB，正式算例采用 0.66 mm 粒距。自然进水全程的显存峰值高于该紧压短窗。初始接触（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/with_surface_tension/sphipc_cuda/base/20261205T113724Z_0a5fbacc/native_raw/preflight.json`） · [步长与预算估算](group4_sponge_squeeze_v2/budget.json) · [12 ms 入孔](group4_sponge_squeeze_v2/rain_entry_12ms.png) · [48 ms 挂珠](group4_sponge_squeeze_v2/screen_48ms.png)

独立干压周期的前 53 ms 用 CUDA，余下 33 ms 用同一程序的 CPU 后端，交接时核对了位置与速度。预蓄水双鸭试验单独考察受击和漂浮。表中正式结果全部来自空池起步的 CUDA 双臂。[干压剖面](group4_sponge_squeeze_v2/dry_section.png) · [检查点](group4_sponge_squeeze_v2/dry_cycle.json) · [逐态形变](group4_sponge_squeeze_v2/dry_cycle.csv) · [预蓄水 20 ms](group4_sponge_squeeze_v2/ducks_wet_20ms.png) · [120 ms 对照](group4_sponge_squeeze_v2/ducks_20_120ms.png) · [局部淋水视频](group4_sponge_squeeze_v2/ducks_local.mp4)

</details>

## 可直接渲染的文件

| 工况 | 每臂 1,385 帧，含初态 | 全接受态轨迹 | 独立审计与质量 | 逐帧读回 |
|---|---|---|---|---|
| 开张力 | review_seq 清单（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/with_surface_tension/sphipc_cuda/base/20261205T113724Z_0a5fbacc/review_seq/sequence_manifest.json`） | 轨迹索引（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/with_surface_tension/sphipc_cuda/base/20261205T113724Z_0a5fbacc/standard_trajectory/index.json`） | 审计（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/with_surface_tension/sphipc_cuda/base/20261205T113724Z_0a5fbacc/audit.json`） | 校验（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/with_surface_tension/sphipc_cuda/base/20261205T113724Z_0a5fbacc/review_validation.json`） |
| 关张力 | review_seq 清单（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/no_surface_tension/sphipc_cuda/base/20261206T072336Z_a7cce783/review_seq/sequence_manifest.json`） | 轨迹索引（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/no_surface_tension/sphipc_cuda/base/20261206T072336Z_a7cce783/standard_trajectory/index.json`） | 审计（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/no_surface_tension/sphipc_cuda/base/20261206T072336Z_a7cce783/audit.json`） | 校验（本地 `runs/g4_v2_production/single/g4_sponge_squeeze_v2/no_surface_tension/sphipc_cuda/base/20261206T072336Z_a7cce783/review_validation.json`） |

两份 `bench export-review <run> --with-tets` 序列均从 `000000` 至 `001384`，逐帧包含 `fluid_*.ply`、按实体及涂层分组的 `solid_*.obj` 和带 `det_F` 的 `solid_tet_*.vtu`。`coatings.mtl` 中前玻璃独立为 `glass_front_coat_6`，不透明度参数 `d = 0.065`。Mitsuba 3 在两臂采用相同的相机、材质和液面重建设置。材质视频每 2 ms 取一对真实外帧，共 169 帧，1280 × 672、24 fps。已将每帧坐标与各自轨迹核对，完整解码并核看 0、84、168、252、336 ms 的画面。[渲染脚本](../../scripts/group4/g4_sponge_v2_render.py) · 视频来源（本地 `runs/g4_v2_production/paired_results/movie/comparison_video.json`） · [导出核验脚本](../../scripts/group4/g4_sponge_verify_review.py)
