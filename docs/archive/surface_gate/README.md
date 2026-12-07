# 物理拍板点的测量与复跑

## 来源与窗口

正式对照取 Phase 2R-1 各套件的 `comparison_manifest.json`，按算例内容指纹定位原生运行。该批 CUDA 求解器提交为 `3d4167e`，本轮起点为主仓 `c3cc2a0`、基准仓 `653fc18`。两版主仓的生产求解源相同。Before 耗时取原运行的进程墙钟。CPU 探针并发执行，其耗时仅留在运行记录中。[基线](../phase2r1_group1_baseline.md) · [各阶段耗时](baseline_profile.csv)

| 探针 | 物理窗口（ms） | 起点 |
| --- | --- | --- |
| 方块变球，水与双倍张力 | 0–36 | 原始方块，完整连续推进 |
| 30° 静滴 | 0–3.2、32–35.2 | 原始半球、已铺展基线的接受态 |
| 90°、140° 静滴 | 32–35.2 | 同时刻基线接受态 |
| 中管 30°、140° | 54–56 | 同时刻基线接受态，沿用 0 ms 外池采样格与液面零点 |
| 亲水下板 | 22–27 | 压合末段跨入拉开段，候选自身的末态传到拉开段 |
| 亲水上板 | 67–73、123–127 | 拉开关键窗与保持段，分别由各自的基线接受态出发 |

每个候选窗继承源状态的位置和速度、材料参考构形、支撑运动、质量、几何、原生步长及所有容差。静滴的 BA 角来自对应液量与重力。毛细管液面有动态波动，表内板间液体高度为粒心最高与最低的垂直距离。持续分离仅在所列窗口内判定。几何列来自原生接受弦独立重放，基线列使用所在完整阶段的审计。Group 1 软板采用 P1，P2 的全域证书由主仓回归覆盖。[逐窗数据](windows.csv)

A 的 11 个窗口有 410 个接受段、59 次拒步，B 为 421 段、70 次，归档基线对应区间为 362 段、11 次。两候选全部接受段的流固 CCD 命中、固固 CCD 命中、连续四面体审计失败合计为 0/0/0。粒子质量固定，独立质量分账的最大浮点差为 $1.26\times10^{-17}$ kg。所有尝试共记录 27,376 个原方程线性相对真残差，最大值为 $9.99997\times10^{-5}$，低于原容差 $10^{-4}$。

外池分账使用实际网格的水平多边形面积。初始外部容量为 $V_{e,0}=A_{\rm cup}(y_{\rm inlet}-y_{\rm bottom})+A_e(h_0-y_{\rm inlet})$，其中 $A_e=A_{\rm cup}-A_{\rm tube,outer}=83.4613$ mm²，$h_0=-0.025$ mm 是首帧格柱液位。外部液量为 $(M-M_{\rm bore})/\rho_0$。假定管口以下充满，外池自由面以平面近似，由末态外部液量减去初始外部容量并除以 $A_e$ 可预测相对首帧的液位。初始质量对应的填充量、末态体相压缩、弯月面和格柱中位数都会影响读数，独立质量与 CCD 审计仍使用原始口径。[外池分账](reservoir_inventory.csv)

## 两个候选

两者保留原单边压力与径向互斥势，令 $t=r/r_c$，粒子对能量为 $K_r\,\frac{2m_i m_j}{(m_i+m_j)\rho_0}\frac{(1-t)_+^3}{3t}$。A 将 $r_c$ 从 $0.80\Delta x$ 移到 $\Delta x$，保持 $R=3\Delta x,\ c_A=4.67$。B 在 A 上取 $R=2.5\Delta x$，并由平面半空间换算 $c_A=6.025789668864375$。两者使用同一 $\epsilon=0.05$、原当前面积润湿势及同一 50 kPa 互斥模量。

半空间以未变形立方点阵的一个自由平面为准。第 $k$ 层（表层 $k=0$）缺失的核权重比例为 $d_k=\sum_{j_z>k}W_R(j)/\sum_j W_R(j)$，定义 $S(R)=\sum_k[\sqrt{d_k^2+\epsilon^2}-\epsilon]$。B 取 $4.67S(3)/S(2.5)$，使两套输入的平面液气能均为 $1.05770\gamma A$。这是固定离散态的能量标定。36 ms 自由滴的应力是独立动力学读数。流体邻接存储为 $O(N\bar n_R)$。水滴末帧每粒子平均表面邻居数（不计自身）为基线 84.7、A 83.9、B 49.0。壁面仍在各可见七点子片样本上按粒子关联建行，CPU 探针沿用原搜索切线。

在相同半空间另施加定容仿射形变 $F=\mathrm{diag}(e^{s/2},e^{s/2},e^{-s})$，其中 $s=\log(A/A_0)$。从各层液气能扣去同形变的无限体相能，再对 $s$ 做中心差分。未松弛点阵上的 $\mathrm d E_{lg}/(\gamma A_0\,\mathrm d s)$，A 为 1.384，B 为 1.679。三个差分步长 $10^{-4}$、$10^{-5}$、$10^{-6}$ 给出相同的前三位有效数。即使两案在初始平面上具有相同能量，改变面积时所做的功也不同。[平面虚功读数](planar_work.csv)

在独立 CPU 源码副本中，以 `c3cc2a0` 的 Release 配置构建 `sphipc_benchmark_cpu`，将 `include/sphipc/particle_potential.hpp` 的 `repulsion_cutoff_ratio` 设为 1。本机将同一改动局限在 CPU 粒子势及其增量功的两个截断表达式，单独链接到同一原生适配器。实验程序位于主仓 `results/phase2_gate/sphipc_dx.exe`。每个运行目录的 `run_meta.json` 记录程序哈希、源输入文件哈希和检查点，`native_raw` 保存实际命令、接受端点、线性原方程残差和审计。

在基准仓根目录可复跑一个候选窗，输出路径需为新目录。完整表通过同一脚本运行上表各个窗和两个候选后生成。

```powershell
$sourceRun=(Resolve-Path 'runs/phase2r1/single/g1_sessile_drop/angle_30/sphipc_cuda/base/*').Path
$cpuProbe=(Resolve-Path '../sphandipc/results/phase2_gate/sphipc_dx.exe').Path
.\.venv\Scripts\python.exe scripts/archive/probe_surface_window.py $sourceRun runs/recheck/short_30 short 32 35.2 --cpu-probe $cpuProbe
.\.venv\Scripts\python.exe scripts/archive/profile_phase2r1.py docs/phase2r1_results runs/recheck/baseline_profile.csv
.\.venv\Scripts\python.exe scripts/archive/summarize_surface_windows.py docs/phase2r1_results runs/phase2_gate runs/recheck/tables
```

## 核查

- **工程复核。** 工作站使用 Release、FP64、CUDA 12.2 NVRTC 和 RTX 4090。干净基线的 PaperAudit CTest 为 41/41，基准仓 pytest 为 47/47。本轮测量改动后 PaperAudit 仍为 41/41，pytest 为 48/48，新增的粒子对解析维里检验覆盖两个互斥截断之间的粒距。
- **自由滴形态。** 图上排显示 $|z-z_{\rm cm}|\le0.5\Delta x$ 的同尺度粒心切片。下排将粒心按 $0.2\Delta x$ 宽的同心球壳计数并除以壳体积，表中波动系数取 $r/\Delta x\in[2,5.6]$ 这些箱的标准差除以均值。两处独立维里探针对水与双倍张力的六条轨迹逐接受帧核对压缩、表面、互斥及总压力，最大绝对差为 $1.03\times10^{-12}$ Pa 以内。[图](free_drop.png) · [分项误差](virial_crosscheck.csv)
- **CPU 对照。** 用原截断在 CPU 上复跑同一自由滴，36 ms 球度 0.99759、中心压差 40.90 Pa，CUDA 基线为 0.99720、39.17 Pa。末态按粒子编号的最大位置差为 2.52 个粒距，说明整窗轨迹对求和顺序敏感。30° 静滴的 32–32.32 ms 和亲水下板的 25–26 ms 短窗中，相应最大位置差为 $2.1\times10^{-15}\Delta x$、$2.5\times10^{-14}\Delta x$ 以内。`cpu_control` 可重放这些同公式检查。
- **保守性与干态。** 沿用现有双面变形三角形固定可见性夹具，亲水、中性、疏水三角分别检查能量有限差分、节点合力和力矩。粒子对 FD 梯度相对误差 $4.88\times10^{-7}$，冻结小系统原方程相对真残差 $1.45\times10^{-17}$ 以内。两组候选在现有干态 FEM 单步对照中位置和速度逐位相同。0.99 倍均匀压缩下互斥令压力增加 0.29%、切线刚度增加 0.53%。静水柱上下截面之差保持 490.50 Pa，两截面的绝对牵引均上移 11.56 Pa，三维保持步漂移为零。[表面梯度与力矩](fixed_surface.csv) · [互斥与静水柱](repulsion_and_column.csv)
- **成本归因。** `baseline_profile.csv` 的流体、表面、线性等百分数以接受段墙钟为分母，线性准备、迭代与验残差的百分数以所有尝试的线性时间为分母。RTX 4090 的首个外层间隔另做三次物理相同的诊断回放。CUPTI 记录设备 kernel 和拷贝，独立主机计时记录 `mirror()`、剪枝拼接、块对角与真残差 `apply`，另一次只读回传矩阵的列长。主机镜像计时含同步等待，不能与设备时间直接相加。单节点一个分量的合并后列长超过 1,024，足以证实排序前的节点关联数超过 1,024。30° 下单列峰值为 9,620，同一因子中最多有 188 个节点越过该界限，90° 单列峰值为 580。长排序核的总时间同时含较短行的路径。[首帧计时](cuda_first_frame.csv) · [接受态重放核对](profile_replay_check.csv)
- **停止条件。** 30° 静滴 8.00 ms 处的旧检查点重现完整步触顶。记录的目标值采用包含 $\Delta t^2$ 的原增量势，表中完整步与拆半步有各自的目标函数。两个半步均通过原始位移、逐节点动量与线性真残差检查。[末轮原始数值](newton_stop.csv)
