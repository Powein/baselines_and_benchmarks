# 长窗结果导航

包球 0–900 ms，水钟 0–240 ms。八支视频均按同一物理时钟显示中心剖面与斜视，图板取全窗六个时刻。Ours 指 `sphipc_cuda`。水钟的蓝色粒子来自上口，橙色粒子来自下口。四个水钟主臂共用配平入口。CUDA 高低黏均用 γ=0.22 N/m，Jeske 高低黏均用张力系数 12000。两场的 Jeske 低黏主臂均保留 0.005 表面黏性。[实验设计、实测结果与复现命令](../14_jeske23_long_window_study.md)

| 对照维度 | 左 / 右 | 包球 | 水钟 |
|---|---|---|---|
| 同物性档，跨求解器 | 高黏 Ours / Jeske23 | [视频](covered_sphere/same_visc_high__ours_vs_jeske/comparison_side_by_side.mp4) · [六时刻图板](covered_sphere/same_visc_high__ours_vs_jeske/comparison_keyframes.png) · [末帧](covered_sphere/same_visc_high__ours_vs_jeske/endpoint_views.png) · [曲线](covered_sphere/same_visc_high__ours_vs_jeske/comparison_curves.png) | [视频](water_bell/same_visc_high__ours_vs_jeske/comparison_side_by_side.mp4) · [六时刻图板](water_bell/same_visc_high__ours_vs_jeske/comparison_keyframes.png) · [末帧](water_bell/same_visc_high__ours_vs_jeske/endpoint_views.png) · [曲线](water_bell/same_visc_high__ours_vs_jeske/comparison_curves.png) |
| 同物性档，跨求解器 | 低黏 Ours / Jeske23 | [视频](covered_sphere/same_visc_low__ours_vs_jeske/comparison_side_by_side.mp4) · [六时刻图板](covered_sphere/same_visc_low__ours_vs_jeske/comparison_keyframes.png) · [末帧](covered_sphere/same_visc_low__ours_vs_jeske/endpoint_views.png) · [曲线](covered_sphere/same_visc_low__ours_vs_jeske/comparison_curves.png) | [视频](water_bell/same_visc_low__ours_vs_jeske/comparison_side_by_side.mp4) · [六时刻图板](water_bell/same_visc_low__ours_vs_jeske/comparison_keyframes.png) · [末帧](water_bell/same_visc_low__ours_vs_jeske/endpoint_views.png) · [曲线](water_bell/same_visc_low__ours_vs_jeske/comparison_curves.png) |
| 同求解器，跨物性档 | Ours 高黏 / 低黏 | [视频](covered_sphere/same_solver_ours__high_vs_low/comparison_side_by_side.mp4) · [六时刻图板](covered_sphere/same_solver_ours__high_vs_low/comparison_keyframes.png) · [末帧](covered_sphere/same_solver_ours__high_vs_low/endpoint_views.png) · [曲线](covered_sphere/same_solver_ours__high_vs_low/comparison_curves.png) | [视频](water_bell/same_solver_ours__high_vs_low/comparison_side_by_side.mp4) · [六时刻图板](water_bell/same_solver_ours__high_vs_low/comparison_keyframes.png) · [末帧](water_bell/same_solver_ours__high_vs_low/endpoint_views.png) · [曲线](water_bell/same_solver_ours__high_vs_low/comparison_curves.png) |
| 同求解器，跨物性档 | Jeske23 高黏 / 低黏 | [视频](covered_sphere/same_solver_jeske__high_vs_low/comparison_side_by_side.mp4) · [六时刻图板](covered_sphere/same_solver_jeske__high_vs_low/comparison_keyframes.png) · [末帧](covered_sphere/same_solver_jeske__high_vs_low/endpoint_views.png) · [曲线](covered_sphere/same_solver_jeske__high_vs_low/comparison_curves.png) | [视频](water_bell/same_solver_jeske__high_vs_low/comparison_side_by_side.mp4) · [六时刻图板](water_bell/same_solver_jeske__high_vs_low/comparison_keyframes.png) · [末帧](water_bell/same_solver_jeske__high_vs_low/endpoint_views.png) · [曲线](water_bell/same_solver_jeske__high_vs_low/comparison_curves.png) |

视频标题使用原始运行名。包球 CUDA 高低档为 `long_high` / `long_low`，Jeske 为 `long_high` / `long_v005`。水钟 CUDA 为 `long_high` / `long_fixed_gamma`，Jeske 为 `long_t12000` / `long_t12000_v005`。

高黏水钟另附一张 240 ms 同框图。从左到右依次为 8800 的同速和配平入口、12000 的同速和配平入口，以及配平入口下的 15000、20000。底行把整圈液粒按方位和高度展开，可检查斜视中被前壁挡住的缺口。[Jeske 张力与入口对照图](water_bell/same_visc_high__ours_vs_jeske/inlet_controls.png)

MP4 与完整轨迹按仓库约定保存在实验机。Git 保存所有图板和曲线。每组的 `comparison_manifest.json` 记录来源轨迹、图片 SHA-256 与回放清单指纹，`playback.json` 记录逐帧时钟，`video_check.json` 记录解码帧数、视频 SHA-256 与对照清单指纹。

## 数值与审计

| 查阅内容 | 数据 |
|---|---|
| 生效材料、输入控制和求解器版本 | [登记工况与原生预检](data/controls.json) · [逐轨迹索引与日志哈希](data/run_index.json) |
| 包球覆盖、滞留、速度、飞滴与长尾 | [逐端点](data/sphere_endpoints.csv) · [末窗汇总](data/sphere_windows.csv) |
| 水钟半径、深度、内收、缺口与脱团 | [逐端点](data/bell_endpoints.csv) · [末窗汇总](data/bell_windows.csv) |
| 逐口应发与实发 | [全窗总账](data/port_totals.csv) · [五个等时段](data/port_intervals.csv) · [CUDA 逐层净空重放](data/cuda_port_layers.csv) · [Jeske 逐层时钟重放](data/jeske_port_layers.csv) |
| 计算成本、独立几何审计和测试 | [真实迭代、耗时与守恒](data/solver_costs.csv) · [pytest 记录](data/pytest.txt) |

数值表也保留纯水张力 CUDA、Jeske 零表面黏性、包球 0.01、原张力水钟及入口和张力扫描。表中的 `arm` 与目录同名，`run_id` 可直接定位原始运行。[主对照选臂与预检](data/controls.json) · [19 条原始轨迹](../../runs/jeske23_long_window/)
