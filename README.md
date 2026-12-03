# sphandipc_bench

本仓提供受控算例、SI 输入导出、求解器适配、独立几何审计、物理测量和可视化。当前主线在 `sphandipc` 修复表面能、湿接触和 CUDA 求解器。本仓沿 `main` 小步更新算例与工具，负责原生接口联调和验收。[主仓入口](../sphandipc/AGENTS.md) · [跨仓联调入口](docs/04_code_agent_prompts.md)

Group 2 的液冠、绕球射流、双射流与水钟按膜厚和发射周期重标定。报告收录 RTX 4090 上的实测读数、三档输入核验、六时刻图板及本地回放。[Group 2 实跑报告](docs/11_group2_mesoscale_results.md) · [算例目录](docs/03_benchmark_catalog_and_baselines.md)

可选的 SPlisHSPlasH 插件提供 `jeske23` 与 `akinci13`。包球、流体链和对撞式水钟使用官方场景派生的几何与共同物理时钟。[外部基线、静滴标定和同窗对比](docs/12_jeske23_baseline_setup.md)

包球的双向物性实验与水钟的逐口发射复核给出了低黏相图、CUDA 满窗结果和同步回放。[双向物性对齐报告](docs/13_jeske23_bilateral_alignment.md)

包球延长至 900 ms，水钟在统一配平入口与深域中延长至 240 ms。两场均提供高低黏跨求解器及同求解器跨物性的成对回放。[长窗实验报告](docs/14_jeske23_long_window_study.md) · [八组视频与图板](docs/jeske23_long_window/README.md)

Group 1 的 18 臂 CUDA 基线和收口复测见 [Phase 3 报告](docs/10_phase3_group1_results.md)。材料选择和历史对照见 [Phase 2R-1 报告](docs/07_phase2r1_results.md)、[表面能阶段 2 拍板单](docs/08_surface_physics_gate.md)（[单页 PDF](docs/08_surface_physics_gate.pdf)）及 [CPU 门控](docs/phase3_convergence_report.md)。

阶段 2 续轮用松弛平面液层标定三组亏缺死区与一组成对势，并完成常规、双倍张力自由滴筛选。[自由滴拍板单](docs/09_surface_followup_gate.md)（[含切片的单页 PDF](docs/09_surface_followup_gate.pdf)）

现行算例采用阶段 3 对照胜出的原 Phase 2R-1 材料，液气支撑为 3 倍粒距、互斥截断为 0.80 倍粒距、亏缺死区为 0、平滑量为 0.05、面积系数为 4.67。历史归档仍按各自记录的材料解释。联调按相同物理定义和 FP64 容差比较 CPU 与 CUDA。常规 CUDA 推进在设备上组装流体切线并检查原方程真残差，完整主机稀疏镜像用于 `--freeze-operators` 等小系统对拍与显式诊断。[开发规格](../SPHandIPC_选项B_开发规格/README.md)

## 运行与验证

从本目录使用虚拟环境运行下面的命令。默认从并列主仓的 `build/` 找可执行文件。Windows 使用 `.exe`。

~~~sh
python -m pip install -e ".[assets,test]"
python -m sphbench solvers check sphipc_cpu
python -m sphbench run smoke_drop --solver sphipc_cpu --export-review --with-tets
python -m pytest -q
~~~

~~~sh
bench suite run smoke --solvers sphipc_cpu sphipc_cuda --export-review --with-tets
bench suite verify g1_cube_to_sphere --resolution base
~~~

每次运行都打印独立输出目录。`runs/phase2r1/` 保存本机完整轨迹，`runs/phase2r1_verify/` 保存报告引用的输入复核资料。图板、曲线、表格和诊断记录可随 Git 交付。轨迹、二进制资产和 MP4 由 `.gitignore` 保留在本地。[运行与扩展手册](docs/05_phase1_workflow.md)

## 接口文档

- [架构与 Benchmark IR](docs/01_architecture_and_requirements.md)
- [原生发射与流出接口](docs/02_emitter_outflow_solver_spec.md)
- [算例、受控变量与适配器](docs/03_benchmark_catalog_and_baselines.md)
