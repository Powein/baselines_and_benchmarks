# 长窗结果导航

包球 0–900 ms，水钟 0–240 ms。每支视频同时显示中心剖面与斜视，按同一物理时钟播放。水钟中蓝色粒子来自上口，橙色粒子来自下口。图板取全窗等间隔六个时刻，末帧可单独放大。Ours 指 `sphipc_cuda`。高、低分别表示报告中登记的材料组合。[实验设计、实测结果与复现命令](../14_jeske23_long_window_study.md)

| 对照维度 | 左 / 右 | 包球 | 水钟 |
|---|---|---|---|
| 同物性档，跨求解器 | 高黏 Ours / Jeske23 | [视频](covered_sphere/same_visc_high__ours_vs_jeske/comparison_side_by_side.mp4) · [六时刻图板](covered_sphere/same_visc_high__ours_vs_jeske/comparison_keyframes.png) · [末帧](covered_sphere/same_visc_high__ours_vs_jeske/endpoint_views.png) · [曲线](covered_sphere/same_visc_high__ours_vs_jeske/comparison_curves.png) | [视频](water_bell/same_visc_high__ours_vs_jeske/comparison_side_by_side.mp4) · [六时刻图板](water_bell/same_visc_high__ours_vs_jeske/comparison_keyframes.png) · [末帧](water_bell/same_visc_high__ours_vs_jeske/endpoint_views.png) · [曲线](water_bell/same_visc_high__ours_vs_jeske/comparison_curves.png) |
| 同物性档，跨求解器 | 低黏 Ours / Jeske23 | [视频](covered_sphere/same_visc_low__ours_vs_jeske/comparison_side_by_side.mp4) · [六时刻图板](covered_sphere/same_visc_low__ours_vs_jeske/comparison_keyframes.png) · [末帧](covered_sphere/same_visc_low__ours_vs_jeske/endpoint_views.png) · [曲线](covered_sphere/same_visc_low__ours_vs_jeske/comparison_curves.png) | [视频](water_bell/same_visc_low__ours_vs_jeske/comparison_side_by_side.mp4) · [六时刻图板](water_bell/same_visc_low__ours_vs_jeske/comparison_keyframes.png) · [末帧](water_bell/same_visc_low__ours_vs_jeske/endpoint_views.png) · [曲线](water_bell/same_visc_low__ours_vs_jeske/comparison_curves.png) |
| 同求解器，跨物性档 | Ours 高黏 / 低黏 | [视频](covered_sphere/same_solver_ours__high_vs_low/comparison_side_by_side.mp4) · [六时刻图板](covered_sphere/same_solver_ours__high_vs_low/comparison_keyframes.png) · [末帧](covered_sphere/same_solver_ours__high_vs_low/endpoint_views.png) · [曲线](covered_sphere/same_solver_ours__high_vs_low/comparison_curves.png) | [视频](water_bell/same_solver_ours__high_vs_low/comparison_side_by_side.mp4) · [六时刻图板](water_bell/same_solver_ours__high_vs_low/comparison_keyframes.png) · [末帧](water_bell/same_solver_ours__high_vs_low/endpoint_views.png) · [曲线](water_bell/same_solver_ours__high_vs_low/comparison_curves.png) |
| 同求解器，跨物性档 | Jeske23 高黏 / 低黏 | [视频](covered_sphere/same_solver_jeske__high_vs_low/comparison_side_by_side.mp4) · [六时刻图板](covered_sphere/same_solver_jeske__high_vs_low/comparison_keyframes.png) · [末帧](covered_sphere/same_solver_jeske__high_vs_low/endpoint_views.png) · [曲线](covered_sphere/same_solver_jeske__high_vs_low/comparison_curves.png) | [视频](water_bell/same_solver_jeske__high_vs_low/comparison_side_by_side.mp4) · [六时刻图板](water_bell/same_solver_jeske__high_vs_low/comparison_keyframes.png) · [末帧](water_bell/same_solver_jeske__high_vs_low/endpoint_views.png) · [曲线](water_bell/same_solver_jeske__high_vs_low/comparison_curves.png) |

MP4 与完整轨迹按仓库约定保存在实验机。上表均使用本目录的相对路径。Git 保存全部图板、曲线以及每组的 `comparison_manifest.json`、`playback.json`、`video_check.json`，分别记载来源轨迹、逐帧时钟与视频 SHA-256。

## 数值与审计

| 查阅内容 | 数据 |
|---|---|
| 生效材料、输入控制和求解器版本 | [登记工况与原生预检](data/controls.json) · [逐轨迹索引与日志哈希](data/run_index.json) |
| 包球覆盖、滞留、速度、飞滴与长尾 | [逐端点](data/sphere_endpoints.csv) · [末窗汇总](data/sphere_windows.csv) |
| 水钟半径、深度、内收、缺口与脱团 | [逐端点](data/bell_endpoints.csv) · [末窗汇总](data/bell_windows.csv) |
| 逐口应发与实发 | [全窗总账](data/port_totals.csv) · [五个等时段](data/port_intervals.csv) · [CUDA 逐层净空重放](data/cuda_port_layers.csv) · [Jeske 逐层时钟重放](data/jeske_port_layers.csv) |
| 计算成本、独立几何审计和测试 | [真实迭代、耗时与守恒](data/solver_costs.csv) · [pytest 记录](data/pytest.txt) |

两条补充 Jeske 轨迹也保存在数值表内。包球的 `long_zero_strong` 保留强黏附并将表面黏性置零，水钟的 `long_v005` 使用 0.005。所有新原始运行均在 [本轮运行目录](../../runs/jeske23_long_window/)。
