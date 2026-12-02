# 表面能与 CUDA 跨仓联调

当前任务在 `sphandipc/main` 实现和验证表面能、湿接触及 CUDA 求解器变更。`sphandipc_bench/main` 负责同步原生接口、输入、测量脚本和联调验收。两个仓库都沿 `main` 提交可独立验证的小步。唯一现行对比基线为 Phase 2R-1 的 Group 1 完整 CUDA 窗口。[主仓开发入口](../../sphandipc/AGENTS.md) · [基线报告](07_phase2r1_results.md)

里程碑 2 已解冻。`R=3dx`、`ε=0.05`、`c_A=4.67`、`0.80dx` 互斥截断、7 点壁面润湿逐点行和仅外函数 `BᵀB` 切线均可重新设计。常规 CUDA 推进以设备常驻为目标，完整主机稀疏镜像只用于 `--freeze-operators` 等小系统对拍与显式诊断。CPU 和 CUDA 按共同物理定义及 FP64 容差比较。[表面能规格](../../SPHandIPC_选项B_开发规格/05_表面能与湿接触设计规格.md) · [GPU 求解规格](../../SPHandIPC_选项B_开发规格/02_GPU求解与子步.md)

## 变更时一起核查

| 位置 | 现有行为与同步项 |
|---|---|
| [catalog_defaults.py](../src/sphbench/catalog_defaults.py) · [native.py](../src/sphbench/adapters/native.py) | `surface_support_ratio=3`、`surface_smoothing=0.05`、`surface_area_scale=4.67` 已写入算例 `physics`。原生适配器下发到 `physics.ini`，会覆盖编译默认。改主仓默认或参数名时同步检查生成算例及已经导出的输入。 |
| [drop_physics.py](../src/sphbench/drop_physics.py) · [m2_measure.py](../../sphandipc/benchmarks/wet_contact_visual/m2_measure.py) | 两处各自重建压力、亏缺表面能与 `0.80dx` 互斥的键力，并以中心球体积平均得到维里压差。模型或截断变化时同步更新两处，并用相同自由滴输入核对分项。主仓探针可读已接受的增量压强，基准探针当前要求增量体积模量为零。 |
| [particle_material.ini](../../sphandipc/scenes/particle_material.ini) | 共用材料显式写入 `surface_area_scale=4.67`。调整表面能时对照解析器默认、湿场景覆盖和基准输入的实际生效值。 |

## 验证顺序

1. 用最小输入复现问题，检查受力方向、能量梯度、守恒和原方程残差。CPU/CUDA 对拍使用相同离散状态和材料，接受段独立复核两类 CCD 及连续 P2。
2. 运行主仓 CTest 和基准仓全量 `pytest`。用 `bench suite verify` 检查受控变量及原生初态，在同一物理窗口运行受影响的 Group 1 对照。
3. 比较物理量、影片和端到端成本并记录输入指纹、求解器提交、容差及首个异常。表面能口径涉及的压差、铺展、液桥承载与留液方向按受影响场景复核。[执行命令](05_phase1_workflow.md)
