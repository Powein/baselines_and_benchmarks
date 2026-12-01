# 02 · `sphandipc` C++/CUDA 原生粒子发射器（Emitter）与流出域（Outflow）扩展规格

> **目标仓库**：`C:\Users\powei\SPHandIPC\sphandipc\`（在独立开发分支实施，验收后合入 `main`）  
> **前置背景**：射流冲刷圆球、双水管水流合并、水钟（Water Bell）与水射流冲击软体 Armadillo 均需要持续流体注入（Emitter）及可选越界回收/流出（Outflow）。本规格在不破坏 `sphandipc` 现有物理红线、区间二分回滚、独立几何审计与 CUDA 常驻内存设计的前提下，给出最小、最稳健的原生扩展方案。

---

## 1. 核心架构原则：固定容量粒子池 + 外层帧边界状态切换

### 为什么不做“子步内动态 `push_back` / 销毁节点”？
如果在一个隐式牛顿子步内部动态增删粒子，会同时击穿 5 条核心不变量：
1. 固体节点索引偏移（`tets`、`tet10`、`surface`、`body_id` 全在 `[nf, n)` 区间）；
2. `IntervalClock::advance` 二分回滚时的拓扑与自由度一致性；
3. `accepted_x.f64` 固定步幅 `(n, 3)` 磁盘流与 `StageFrames` 随机读取；
4. `--audit-material-geometry` 逐段独立 CCD 审计的起点-终点对应关系；
5. CUDA 的全局节点号、自由度布局和步首冻结算子。

### 推荐方案：预分配固定容量流体池 + `active` 掩码 + 仅在外层帧边界变迁
- **固定容量。** 输入资产预留全部流体槽位，包含初始液体和喷口储备。整个轨迹的固体节点始终位于 `[nf,n)`。
- **激活掩码 `State::fluid_active`**：长度为 `nf` 的 `std::vector<uint8_t>`（1 = 活跃流体粒子，0 = 休眠/已流出槽位）。
  - 若输入未提供 `active_initial.bin`、`emitters.txt` 与 `outflows.txt`，则 `fluid_active` 默认全 `1`——**与现有 38 项 CTest 及所有既有算例保持逐字节兼容**。
- **只在“已接受的外层帧边界”执行发射与流出（NEVER inside `IntervalClock::advance`）**：
  - 每次准备推进第 $k$ 个外层区间 $[t_k, t_{k+1}]$ 之前（此时上一外层区间已完全接受、无待走二分栈）：
    1. Outflow 检测把命中流出条件的活跃槽位置 0，清零速度并保留最后坐标。回收资格取决于拥有该槽位的喷口及其使用历史。
    2. 喷口在生效窗内按预定层时刻生成截面候选。逐个核验活跃粒子净空、当前固体表面净空及碰撞四面体占据情况，然后从本喷口的可用区间取槽位，写入位置和初速并激活。
    3. 将本次外层边界的粒子增减事件写入 `particle_events.csv`，再调用 `clock.advance(...)` 推进 $[t_k, t_{k+1}]$。
  - **关键收益**：在任意外层区间 $[t_k, t_{k+1}]$ 的整个隐式求解与可能的二分回滚过程中，**活跃粒子集合严格恒定**！回滚、二分、重放与原逻辑完全同构。

---

## 2. 输入文件协议（完全向后兼容）

所有新文件均放在原有数组接口的 `ASSET_DIR` 和 `RUN_DIR` 中且均为**可选**：

### 2.1 `ASSET_DIR/active_initial.bin`（可选）
- 格式：`uint8` 数组，长度 `nf`（`1` 表示 `t=0` 已激活，`0` 表示预留池休眠槽位）。
- 省略时默认全 `1`。
- 休眠槽位可与其他粒子或材料面重合，输入坐标须有限。`mass[i]` 是该槽位激活时的正质量，通常取 $\rho_0 \Delta x^3$。休眠初速自动归零。

### 2.2 `RUN_DIR/emitters.txt`（可选）
按行定义，忽略空行和 `#` 注释行，每行一个发射器：
```text
# shape ox oy oz nx ny nz tx ty tz p1 p2 vx vy vz t_start t_end spacing clearance recycle slot_first slot_count
disk  -0.018 0.012 0.0   1 0 0   0 1 0   0.0018 0.0   2.2 0.0 0.0   0.0 0.045  0.0004 0.00022  0  0 20000
rect   0.000 0.025 0.0   0 -1 0  1 0 0   0.0020 0.001 0.0 -1.5 0.0  0.0 0.080  0.0004 0.00022  1  20000 20000
```
字段定义（全部 SI 单位）：
1. `shape`：`disk`（圆形截面，`p1 = radius_m`, `p2 = 0`）或 `rect`（矩形截面，`p1 = half_u_m`, `p2 = half_v_m`）；
2. `(ox, oy, oz)`：发射截面中心坐标（m）；
3. `(nx, ny, nz)`：法向单位矢量（内部自动归一化）；`(tx, ty, tz)`：截面局部切向参考矢量（内部 Gram-Schmidt 正交化构成右手法系 $(\mathbf{u}, \mathbf{v}, \mathbf{n})$）；
4. `(vx, vy, vz)`：发射初速度（m/s），要求沿法向分量 $v_n = \mathbf{v}\cdot\mathbf{n} > 0$；
5. `t_start, t_end`：工作时间窗（s），仅在 `t_start <= t < t_end` 发射；
6. `spacing` 为截面网格和层间推进的正间距（m），输入时显式给出。
7. `clearance`：发射前与现有活跃粒子和固体三角面的最小净空距离（m，必须 $> 0$，推荐 $\ge \max(0.55\,\Delta x, d_{\text{hat,fs}})$）；
8. `recycle`：`0`（一次性槽位，耗尽则停止该发射器并记录告警，保持全局粒子编号唯一）或 `1`（允许复用被 Outflow 回收的槽位）；
9. `slot_first, slot_count` 指定该喷口独占的半开区间，所有槽位必须位于流体前缀内且非固定。各喷口区间须互不重叠。

**发射触发判据（确定性层发射）**：
- 第 k 层的预定时刻为 $t_\mathrm{start}+k\,\mathrm{spacing}/v_n$，从第 0 层起算。CPU 和 CUDA 共用边界调度。生效窗内同一边界积欠两层则报错，须减小外层步长。
- 两种截面均使用居中整数网格，圆口再按半径裁切。按 v 再按 u 递增枚举，顺序取最低可用槽号。每个通过净空的候选立即加入本次边界的空间查询。即便本层全部受阻或没有可用槽位，层号也前进。
- 使用当前接受构型，先按包围盒筛查候选，再测点至三角面的完整最近特征距离，用定向谓词排除位于碰撞四面体内部或边界的点。独立的纯三角形墙按双面薄壁处理。

### 2.3 `RUN_DIR/outflows.txt`（可选）
按行定义，忽略空行和 `#` 注释行：
```text
# kind  min_x min_y min_z  max_x max_y max_z  t_start t_end
outside_aabb  -0.04 -0.02 -0.04   0.06 0.05 0.04   0.0 10.0
inside_aabb   -0.05 -0.03 -0.05   0.05 -0.015 0.05 0.0 10.0
```
- `outside_aabb`：活跃粒子离开 `[min, max]` 包围盒即停用回收；
- `inside_aabb`：活跃粒子进入 `[min, max]` 吸收盒即停用回收；
- 仅在 `t_start <= t <= t_end` 生效。

---

## 3. 物理模块与 CUDA 后端的精确语义

### 3.1 休眠流体粒子（`fluid_active[i] == 0`）的统一契约
对于任意休眠流体粒子 $i \in [0, n_f)$：
1. **自由度约束**：在牛顿与线性求解中视为固定（等效 `dof_fixed = state.fixed[i] || (i < nf && !state.fluid_active[i])`），位移增量 $\Delta \mathbf{x}_i \equiv \mathbf{0}$，速度保持 $\mathbf{0}$，右端项与梯度严格为 $\mathbf{0}$，惯性项与重力项不计入能量和外功。
2. **流体邻域与密度/压力/互斥**：不插入空间哈希表，不作为邻居被查询，能量/梯度/Hessian/PSD 行贡献均为 $\mathbf{0}$。
3. **表面张力与润湿势**：不参与液气数密度亏缺计算，不参与壁面润湿积分，不产生任何界面能。
4. **体相黏性与壁面黏性**：不参与黏性速度拟合与湿面积覆盖统计，不计入冻结基底 CSR。
5. **流固 IPC 与流固 CCD**：
   - `Contact::freeze` 与试探求值跳过 `!fluid_active[i]`；
   - `Contact::feasible_step` 和 `trajectory_intersections` 在宽相位排除休眠槽位。
   - `initial_contact.csv` / `--contact-health` 仅统计活跃流体粒子与固体。
6. **粒子增量散度（`incremental_bulk_modulus`）**：休眠粒子无增量行。

### 3.2 CUDA 后端（`backends/next/`）改造点
保持 Stage 2 的“CPU/CUDA FP64 同输入逐项对拍 $\le 10^{-8}$”铁律：
1. CUDA 建图线程缓存容量为 `nf` 字节的设备掩码。掩码内容变化时上传，常规固定粒子输入传空指针。
2. `cuda_stencil.cu`（哈希构建、粒子-粒子候选、粒子-壁面候选与射线遮挡）：建表与遍历内核入口统一检查 `if (!d_fluid_active[i]) return;`。
3. `cuda_surface.cu` / 压力 / 互斥 / 冻结体黏性设备核：基于压缩后的活跃邻接自然跳过休眠粒子；核函数入口对非活跃粒子直接输出零能量与零梯度。
4. `cuda_pcg.cpp`：约束掩码合并 `fixed || !fluid_active`，确保设备 PCG 的 `Av`、3×3 块 Jacobi、点积归约与 CPU 原方程回代完全一致。
5. 坐标、线性自由度及掩码大小由池容量决定，邻接和冻结项存储随实际活跃链接数变化。Newton 迭代复用现有设备算子和工作区。

例如 30,000 槽的设备掩码占 30,000 字节，每个接受段的磁盘掩码也占 30,000 字节。一次发射边界为活跃粒子建立净空网格，每个候选最多查询相邻 27 格，并检索材料包围盒树。只有发射边界需要这两项查询。求解子步沿用现有支撑半径和 FP64 算子。

---

## 4. 轨迹输出、检查点重启与独立几何审计

### 4.1 输出与追踪文件
只要运行中存在 `active_initial.bin`、`emitters.txt` 或 `outflows.txt` 之一：
1. **`accepted_active.u8`**：每接受一条物理弦段，顺序追加写入 `nf` 字节的 `uint8` 掩码（对应 `accepted_x.f64` 中该段端点的活跃状态）。
2. **`particle_events.csv`**：记录外层帧边界发生的每一次发射与流出：
   `outer_frame,time_s,event_type,source_id,particle_id,x_m,y_m,z_m,vx_m_s,vy_m_s,vz_m_s`。帧号从 1 开始，源编号和槽号从 0 开始。`spawn` 保存出生状态，`despawn` 保存流出前状态。同一边界允许同槽位先流出再发射。
3. **检查点（`state_N/` 与 `final_state/`）**：
   - `active.bin` 和 `used.bin` 各含 `nf` 个 uint8，分别记录当前活跃和曾经使用的槽位。`emitter_layers.txt` 首行是最近已处理的外层帧号（初态为 0），后续每个喷口一行已处理层数。
   - `--replay-step` 读取检查点时恢复 `active.bin` 与发射器状态，确保断点续跑与不中断连续运行**逐位一致**。

### 4.2 `--audit-material-geometry` 独立审计规则
当运行目录包含 `accepted_active.u8` 时：
1. 从初始状态读取 `active_initial.bin`（缺省全 1）及 `x_initial.bin`。
2. 逐段读取 `accepted_x.f64` 与 `accepted_active.u8`：
   - 仅当粒子 $i$ 在本段起始（经外层边界事件更新后）与段末均为 `active == 1` 时，对该粒子执行流固连续碰撞检查（Tight Inclusion CCD）；
   - 对于在段首外层边界新发射（`0 -> 1`）的粒子：核验其发射初态满足 `clearance > 0`（无初态穿墙），并从发射位置到段末位置正常执行流固 CCD！
   - 对于在外层边界已停用（`1 -> 0`）的粒子：跳过该段及后续段的流固 CCD，直至其被重新发射；
   - 固固 CCD 与连续 P2/P0 四面体全段正向性证书照常执行，要求 `0 / 0 / 0`。
3. 审计输出 JSON 保持向后兼容，新增摘要字段：`spawned_particles`、`despawned_particles`、`max_active_particles`、`spawn_clearance_failures`（必须为 0）。

---

## 5. 验收测试矩阵（全部注册进 `sphandipc` CTest）

1. **零回归检查**：无 `emitters.txt`/`outflows.txt`/`active_initial.bin` 时，既有 38 项 CTest 全绿；青蛙/撞击锚点轨迹逐字节一致。
2. **单测 `emitter_outflow_cpu`**：
   - 圆口和矩形口向倾斜固定板附近射流，检测真实流固接触、两种 AABB 流出和两种回收策略。另一个四面体输入在同一边界跨固体复用活跃槽位，再篡改首段端点来验证审计能捕获穿墙。
   - 验证：休眠粒子梯度/受力/能量/外功严格为 0；新发射粒子无初态穿透；独立 `--audit-material-geometry` 全部 0/0/0 且 `spawn_clearance_failures == 0`。
3. **区间二分与回滚单测 `emitter_rollback`**：
   - 分别用 `common_splits.txt` 预记二分和配对时钟在候选收敛后否决，比较两种路径的事件、端点及物理时钟。在完整边界、左半段和首段失败的检查点重放，逐字节比较 x/v、掩码、使用历史、发射层号及累计功。
4. **CPU vs CUDA 对拍单测 `emitter_cuda_parity`（启用 Next 时注册）**：
   - 在含“已激活粒子 + 休眠池粒子 + 可变形 P2 软块 + 润湿面”的冻结快照上，验证压力、互斥、液气、润湿、体黏性、壁面黏性及联合 PCG 的能量/梯度/Av/对角块与 CPU FP64 参照相对 L2 差 $\le 10^{-8}$；
   - 短轨迹（如 20 步，跨越多次发射与流出）CPU vs CUDA 接受时钟、发射事件与位置误差在 FP64 容差内，独立几何审计均为 0/0/0。
5. **参数与文档同步**：更新 `sphandipc/SOLVER_PARAMETERS.md` 和 `sphandipc/benchmarks/README.md` 记录新输入文件与审计字段，通过 `ctest -R '^solver_parameters$'`。

### Phase 0 验证记录

提交 `3d4167e` 的 Windows Release 启用 Next、cuDSS 和 PaperAudit，41/41 项 CTest 通过。Linux x86-64 的 CPU 运行器及数组入口已交叉编译、链接。RTX 4090 上，带休眠槽位的湿润 P2/P0 快照各项能量、梯度、Av 与对角块的最大相对 L2 差为 1.78 × 10⁻¹⁵ 以内。20 帧双喷口各端均发射 55 次、流出 55 次，最多同时活跃 11 个粒子。活跃位置的相对 L2 差为 1.25 × 10⁻²⁰，两类 CCD、整段正向证书及出生净空失败数均为 0。[原生输入与审计格式](../../sphandipc/benchmarks/README.md#连续射流的轨迹和审计) · [可复跑的三项测试](../../sphandipc/tests/emitter_outflow.py)
