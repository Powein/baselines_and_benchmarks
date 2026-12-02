# 03 · 算例基准总目录、消融矩阵与图形学基线适配契约

> **设计原则**：面向图形学顶会/顶刊（SIGGRAPH / TOG）双轴叙事——  
> - **轴 A（对比 CPS / Sticky IPC 等无真实湿润方法）**：证明统一粒子流体 + 表面张力 + 润湿能够原生涌现接触角、毛细管、液桥、残液转移、弹毛细折纸和润湿切换，且无经验“假胶水”。  
> - **轴 B（对比 Akinci / Jeske / Probst / Liu 等传统湿润或接触线方法）**：证明统一联合隐式 + 流固/固固 IPC + P2/P0 全域防翻转势能在高速撞击、薄软体折皱、多体湿颗粒和复杂 3D 资产自接触下实现 **0 穿透、0 翻转**。
>
> **迁移决议**：迁入并标准化 `coating_swap`；**正式放弃皮搋子（plunger），不迁入**；青蛙算例作为重点重构对象（`frog_capture_v2`），取代旧版简陋几何与回弹未达标的旧例。

---

## 1. 全量算例基准总表（4 组共 16 个算例）

> 粒子规模预算参考单卡 **24 GB RTX 4090**（`sphandipc` Stage 2 实测 47k 粒子显式峰值约 2.54 GiB）：  
> - `base`（快速验证/调参/预览）：2k – 12k 粒子  
> - `standard`（正式对比与消融主力档）：12k – 45k 粒子  
> - `fine`（论文主图与网格加密收敛确认）：35k – 80k 粒子

### Group 1 · 基础 Adhesion & Cohesion 机理验证（P0 首批落地，无 Emitter 依赖）

Group 1 的登记参数如下，完整 CUDA 窗口、观测值、影片与原生耗时见 [Phase 2R-1 实跑报告](07_phase2r1_results.md)。

| ID | 算例名 | 核心物理展示 | 几何与初始条件（SI 基准） | 受控对照 / 消融臂（`arms`） | 专属定量指标（`metrics` 插件） |
|---|---|---|---|---|---|
| `g1_sessile_drop` | 平面静滴 | 涂层与铺展 | 半径 2 mm 半球，base 粒距 0.25 mm，40 ms | 30°、60°、90°、120°、140° 与 `no_surface_tension` | 高度、足印半径、表观角、Bashforth–Adams 重力修正、最低粒子高度 / 粒距 |
| `g1_capillary_tube` | 毛细升降 | 管内接触角与 Jurin 标度 | 开口杯半径 5.8 mm，水深 6.5 mm，管浸深 5.4 mm，内半径 1.6 / 2.2 / 2.8 mm，60 ms | 内壁 30° / 140° / 90°，ρ = 1,000 kg/m³，γ = 0.070 N/m，外壁与端面 90° | 管内相对外池液位、近壁减中心高度、外池偏移、净进液量折合柱高、Jurin 高度与比值 |
| `g1_cube_to_sphere` | 方块变球 | 零重力下表面张力驱动收缩 | 边长 4 mm，base 为 10³ 个粒子，36 ms | `standard` / `high_gamma` / `high_viscosity` / `no_surface_tension` | 凸包球度、惯性轴比、中心球内三项机械维里压差、外壳 / 核心密度、Laplace 压差 |
| `g1_droplet_coalescence` | 双滴合并 | 接触、颈生长与后续形变 | 两个半径 1.6 mm 的液滴，初始名义表面间隙 0.504 mm，速度 ±0.08 m/s，40 ms | `water_merge` / `viscous_merge` / `asymmetric_radii` / `no_surface_tension` | 首次连通时刻、单连通液颈等效半径、混合液体中截面、连通分量、惯性轴比 |
| `g1_coating_swap` | 涂层互换 | 断桥后残液的优势侧 | 上板半径 5 mm，初始板距 5 mm，25 ms 压下 1 mm、70 ms 拉开 7 mm、35 ms 保持 | 软 / 刚上板各自互换 40° / 115°，另有双中性臂 | 末次连桥至首个持续分离端点、逐槽互斥归属、上板残液比例和配对优势侧符号 |

---

### Group 2 · 中等尺度 Adhesion + Cohesion 经典流体现象（依赖 Phase 0 原生 Emitter/Outflow）

当前液冠使用开口圆杯，水钟使用 12° 锥帽靶柱，对撞射流主视图为 YZ。四组当前几何已通过三档原生初态体检，完整窗口有待复核。[逐臂体检表](phase2r1_results/verification.csv)

| ID | 算例名 | 核心物理展示 | 几何与发射器配置（SI 基准） | 受控对照 / 消融臂（`arms`） | 专属定量指标（`metrics` 插件） |
|---|---|---|---|---|---|
| `g2_stream_over_sphere` | 水流冲刷圆球（Coandă 润湿） | **中尺度 Adhesion + Cohesion**：水流沿亲水球体表面完整包裹贴合流下 vs 疏水弹开 | 直径 $D=12\text{ mm}$ 固定球体（可扩展软球臂）；正上方圆口 Emitter（半径 1.8 mm，初速 $v_y = -1.2\text{ m/s}$）；底部 `outside_aabb` Outflow | `hydrophilic_30` / `neutral_90` / `hydrophobic_130` / `no_surface_tension` / `soft_hydrophilic`（软球变形对照） | 球面分纬度（上/赤道/下半球）湿覆率（coverage %）、水流分离角 $\theta_{\text{sep}}$、水在球面附着质量、球所受竖向总载荷 |
| `g2_droplet_crown_splash` | 水滴落入水缸液冠 | **中尺度 Cohesion + 冲击**：高速液滴撞击浅液池形成对称液冠与冠状边缘细滴 | 半径 7.5 mm 开放圆杯 + 浅液池（深 2.5–3.5 mm）+ 上方大水滴（半径 2.2 mm，初速 $v_y = -2.2\text{–}-3.0\text{ m/s}$，纯固定粒子数，不需 Emitter） | `standard_water` / `low_gamma` / `no_surface_tension`（对照碎散飞溅 vs 光滑液冠）/ `high_viscosity` | 液冠最大高度与最大径向扩展半径 $R_{\text{crown}}(t)$、飞溅出池颗粒占比、液面动能耗散曲线 |
| `g2_colliding_jets` | 双水管水流合并（Liquid Sheet） | **中尺度 Cohesion**：两股相向倾斜射流碰撞并靠表面张力聚合成稳定光滑液膜 | 两个对称倾斜刚性喷嘴（夹角 $60^\circ$–$90^\circ$）+ 两个独立圆口 Emitter（互不重叠槽位，初速 $1.8\text{ m/s}$）+ 域边界 Outflow | `standard_water` / `high_gamma` / `no_surface_tension`（撞后穿插散开无法形成稳定闭合液膜）/ `viscous` | 合并液膜展宽、最小厚度与平面度（沿法向 RMS 厚度）、液膜边界边缘闭合度、稳态阶段主连通分量占比 |
| `g2_water_bell` | 水冲击圆柱产生“水钟” | **中尺度 Cohesion + 动量-张力平衡**：垂直射流撞击小圆盘/圆柱顶面形成经典 Savart 钟形液膜 | 直径 6.4 mm 的 12° 锥帽，半径 1 mm 的支撑杆+ 正上方垂直圆口 Emitter（半径 1.6 mm，初速 $v_y=-2.0\text{–}-2.8\text{ m/s}$）+ 底部 Outflow | `standard_bell` / `high_gamma_closed`（向内收缩闭合形成完整钟形）/ `no_surface_tension`（纯伞状外飞不回拢）/ `speed_sweep` | 水钟最大半径 $R_{\max}$、闭合收口半径 $R_{\text{close}}$ 与高度、液膜连通完整度、轴对称均方差 |

---

### Group 3 · IPC 防穿透 + 湿润高速/复杂几何耦合（P1 核心对比组，直面 CPS）

| ID | 算例名 | 核心物理展示 | 几何与资产配置（SI 基准） | 受控对照 / 消融臂（`arms`） | 专属定量指标（`metrics` 插件） |
|---|---|---|---|---|---|
| `g3_armadillo_water_jet` | 水射流冲击软体 Armadillo | **对标 CPS + 湿润差异 + 薄结构防翻转**：高速射流冲击软 Armadillo，亲水包裹拖拽 vs 疏水弹开，薄耳/四肢剧烈变形 0 翻转 0 穿模 | 资产 `stanford_armadillo`（高 20 mm，P2/P0 四面体，脚底固定，`E=15–30 kPa`，$\nu=0.45$）+ 侧前方圆口 Emitter（初速 $2.0\text{–}3.0\text{ m/s}$）+ Outflow | `hydrophilic` / `hydrophobic` / `no_surface_tension` / `rigid_armadillo` / 外部基线 `cps` & `akinci` | 躯干与双耳峰值挠度、Armadillo 表面覆盖率与附着液量、总流体冲量、独立 CCD 穿透数与最小 $\det F$ |
| `g3_armadillo_dip_lift` | 软体 Armadillo 浸液提起与挂滴 | **利用复杂凹凸盔甲与细指尖**：从液体池匀速提起再停留/轻甩，展示凹凸缝隙残液滞留、指尖拉丝滴落与薄耳垂弯 | 资产 `stanford_armadillo`（高 20 mm，背部/头部局部夹持驱动提起）+ `sample_bath_avoiding_solids` 生成初始安全液池（无 Emitter） | `hydrophilic_viscous` / `hydrophilic_water` / `hydrophobic` / `dry_motion` / `rigid_lift` | 提起后不同停留时刻的带出残液质量（总计 + 盔甲/指尖分区）、最长拉丝断桥时刻、驱动端提拉峰值增力 |
| `g3_wet_soft_balls_collision` | 湿润软体球高速碰撞 | **对标 IPC 碰撞 + 黏度主导回弹/黏附**：两颗表面包覆等厚液膜的软体球高速对撞（或斜撞），仅改变液膜黏度观察反弹 vs 粘住 | 两颗直径 8 mm 软体球（P2/P0，`E=20–40 kPa`，$\nu=0.46$）+ `sample_surface_film` 生成 0.4–0.6 mm 包覆液膜，相对速度 $1.5\text{–}2.5\text{ m/s}$ | `dry` / `thin_liquid` ($\mu=0.01\text{ Pa}\cdot\text{s}$) / `mid_liquid` ($\mu=0.2$) / `thick_liquid` ($\mu=2.0\text{–}5.0$) / `no_wetting` / 外部基线 `cps` & `sticky_ipc` | 碰撞恢复系数 $e$（分离速度/入射速度）、最大压缩变形、碰撞后是否粘连（液桥持续时间与最小球心距）、撞击瞬间 0 穿模 0 翻转审计 |

---

### Group 4 · “只有我们能做到”的高自接触 + 强湿润杀手级算例（论文主图 / Teaser 候选）

| ID | 算例名 | 核心物理展示 | 几何与资产配置（SI 基准） | 受控对照 / 消融臂（`arms`） | 专属定量指标（`metrics` 插件） |
|---|---|---|---|---|---|
| `g4_capillary_origami` | 表面张力折纸（花瓣合拢） | **弹毛细大变形 + 花瓣自接触 IPC**：水滴滴在多瓣柔顺花瓣中心，靠表面张力拉起花瓣折叠成花苞，边缘合拢自接触 0 穿模 0 翻转 | 程序化/资产化 4 瓣或 6 瓣薄弹性体花瓣（厚 0.35–0.45 mm，单/双层 **P2/P0** 四面体防弯曲锁死，中心底面微区固定，`E=5–20 kPa`，$\nu=0.45$，`solid_contact_model=material`）+ 中心亲水液滴 | `hydrophilic_fold`（40° 完整闭合）/ `hydrophobic_flat`（120° 不折或外滑）/ `no_surface_tension` / `p1_ablation`（展示 P1 弯曲锁死对比 P2/P0）/ 外部基线 `liu22` & `sticky_ipc` | 花瓣平均折叠角 $\alpha(t)$（$0^\circ \to 90^\circ+$）、相对瓣尖间距、花瓣合拢后的**固固自接触约束数**与独立 0/0/0 审计、包裹液量占比 |
| `g4_bunny_ear_clumping` | Stanford Bunny 双兔耳毛细吸合 | **经典资产特性 + 弹毛细吸合 + 双耳自接触 IPC**：软 Bunny 双耳间洒水/贴液滴，表面张力将两只长耳拉拢贴合，再晃动/复位验证液桥拉扯与防自穿模 | 资产 `stanford_bunny`（高 18 mm，P2/P0 四面体，底面固定；躯干稍硬 `E=40 kPa`、双耳区域软 `E=4–10 kPa` 通过逐单元 `tet_young.bin` 分区！）+ 双耳间液滴/细液带 | `hydrophilic_clump` / `hydrophobic_open` / `dry_shake` / `no_wetting` / `rigid_bunny` | 左右耳尖欧氏间距 $d_{\text{ears}}(t)$、耳间最小表面间隙、双耳固固自接触数与 0 穿模审计、耳间液桥质量与保持时间 |
| `g4_wet_soft_beads` | 多软体小球湿颗粒团聚 | **高密度多体固固+流固自接触**：20–40 颗柔顺软球（直径 3 mm，P1/P2）与适量高张力/亲水液体在容器内自由混合、压实或倾倒，靠毛细液桥粘成软黏团块 | 容器 + 24–36 颗程序化高质量四面体软球（随机抖动排布，严格无初穿）+ 间隙液滴/液膜；阶段：自由沉降混合 → 侧面推板/抬升或撤壁看坍塌角度 | `wet_hydrophilic`（成团不散、大休止角）/ `dry_beads`（散落滚开）/ `wet_hydrophobic` / `no_surface_tension` / 外部基线 `cps` & `sticky_ipc` | 团聚最大连通球簇大小（经液桥连接）、撤壁后堆高/休止角与横向展宽、活跃固固+流固约束总数、全程 0 穿模 0 翻转 |
| `g4_frog_capture_v2` | 青蛙舌尖捕虫（精修主力版） | **论文主打机理验证**：修正旧版简陋方柱几何与停手回弹未达带回门槛的缺陷，真实展示“干弹开 / 稀滑脱 / 稠带回保持” | **精修资产**：流线型软舌头网格（带微凹/柔顺舌尖衬垫，P2/P0，合理舌体/舌尖刚度分区）+ 真实感昆虫/球囊猎物网格（带质量与惯性标定）+ 贴合舌尖的 `sample_surface_film` 液膜；重新标定前伸减速/贴合停留/回拉速度曲线，确保稠液停手后猎物稳定带回且保持于初态后方 | `dry` / `thin` / `thick` / `rigid_tongue_thick` / `no_wetting_thick` / 外部基线 `sticky_ipc` & `cps` | 猎物轴向位移 $\Delta x(t)$（换向/回拉末/停手末三锚点均达清晰带回判据）、舌尖包覆接触面积、液桥质量与断桥时间窗、全程 0/0/0 独立几何审计 |

---

## 2. 优先级分批实施路线

- **P0（基础设施 + 基础验证，先打通全链路）**：`g1_sessile_drop`、`g1_capillary_tube`、`g1_cube_to_sphere`、`g1_droplet_coalescence`、`g1_coating_swap`、`g2_droplet_crown_splash`（均无 Emitter 依赖，可先验证框架全链路，与 Phase 0 C++ Emitter 开发并行推进）。
- **P1（Emitter 落地后的中尺度流体 + 复杂资产 IPC 对比）**：`g2_stream_over_sphere`、`g2_colliding_jets`、`g2_water_bell`、`g3_armadillo_water_jet`、`g3_wet_soft_balls_collision`、`g3_armadillo_dip_lift`。
- **P2（杀手级论文主图与青蛙精修）**：`g4_capillary_origami`、`g4_bunny_ear_clumping`、`g4_wet_soft_beads`、`g4_frog_capture_v2`。

---

## 3. 图形学权威基线对比矩阵与 `SolverAdapter` 契约

### 3.1 权威基线定位与能力矩阵

| `solver_id` | 对应论文 / 方法 | 对比叙事角色 | 表面张力 | 亲疏水润湿 | 不可压软体 (P2/P0) | 无穿透 IPC/CCD | 原生 Emitter | 粒子残液追踪 | 典型 `N/A` 指标 |
|---|---|---|---|---|---|---|---|---|---|
| `sphipc_cuda` / `sphipc_cpu` | **本文方法（Ours）** | 主线方法 | ✅ | ✅ | ✅ | ✅ | ✅ (Phase 0) | ✅ | 无 |
| `sphipc_ablation_*` | 内部消融（干/无润湿/无张力/刚体/P1） | 拆解各物理项贡献 | 可控 | 可控 | 可控 | ✅ | ✅ | 干组 N/A | 干组流体指标为 `N/A` |
| `cps_xie23` | **Xie et al., SIGGRAPH 2023 (CPS)** | 轴 A 主对照：有 SPH+FEM+IPC，无表面张力/润湿，代理分裂 | ❌ | ❌ | 部分(P1) | ✅ | 视实现 | ✅(无润湿) | 接触角、毛细升、折纸合拢均失效或对比归零 |
| `sticky_ipc` | **Fang et al., SIGGRAPH 2023 (Sticky IPC)** | 轴 A 对照：纯固体“假胶水”，无流体粒子 | ❌(等效) | ❌ | ✅/P1 | ✅ | ❌ | ❌ | 残液质量、液桥、液冠、毛细管、接触角全记 `N/A` |
| `akinci13` | **Akinci et al., TOG 2013** | 轴 B 经典基线：显式 SPH 表面张力 + 黏附 | ✅ | ✅ | ❌(刚壁/弱耦合) | ❌ | ✅ | ✅ | 软体翻转/自接触 IPC 记 `N/A` 或显式报告穿透数 |
| `jeske23` | **Jeske et al., TOG 2023** | 轴 B 现代隐式 SPH 表面张力基线 | ✅ | ✅ | ❌(刚壁) | ❌ | ✅ | ✅ | 同上 |
| `probst24` | **Probst & Teschner, TOG 2024** | 轴 B 最新统一压力-张力-摩擦 SPH 基线 | ✅ | ✅ | ❌(刚壁) | ❌ | ✅ | ✅ | 同上 |
| `liu22` | **Liu et al., TOG 2022** | 轴 B 软体湿润与弹毛细折纸标杆（接触线法） | ✅ | ✅ | 软体/壳 | ❌(非全粒子IPC) | ❌ | ❌(网格界面) | 粒子残液编号追踪、高速断桥残滴记 `N/A` |

> **公平性红线（绝不弄虚作假）**：
> 1. 若某外部基线不具备某物理能力（例如 Sticky IPC 无流体），必须在其 `capabilities.json` 中显式声明，汇总表显示 `N/A`，绝不填 0 冒充“无残液”或“无误差”。
> 2. 若某外部基线只能吃 P1 四面体（不支持 P2/P0），Adapter 须在 `run_meta.json` 明确记录“使用同一套碰撞外表面与等价 P1 四面体”，同时本方法需补跑一档 `sphipc_p1` 作为完全同网格对照。
> 3. **统一口径几何复查**：凡输出标准粒子与四面体顶点轨迹的外部基线，`sphbench` 均可用统一的独立检查器（调用 `sphipc_benchmark_cpu --audit-material-geometry` 或标准段端点穿模/四面体体积检查）测出**真实的穿透数和翻转数**，直接作为表内量化证据！

### 3.2 `SolverAdapter` Python/CLI 接口契约

内置 CPU/CUDA 适配器位于 `src/sphbench/adapters/`。外部包通过 `sphbench.adapters` entry point 注册实现。当前原生适配器声明 `emitter_outflow=true`，动态算例通过可执行文件的原生体检检测协议支持。能力字段、缺测口径和接入示例见[运行与扩展手册](05_phase1_workflow.md)。

```python
class SolverAdapter(ABC):
    solver_id: str

    @abstractmethod
    def capabilities(self) -> dict:
        """返回固定 schema 的能力声明 dict，用于自动校验算例兼容性与 N/A 标记。"""

    @abstractmethod
    def check_available(self) -> dict:
        """返回版本与硬件元数据，启动失败时抛出具体异常。"""

    @abstractmethod
    def prepare_input(self, case_bundle_dir: Path, native_work_dir: Path) -> None:
        """将标准 Benchmark IR v2 转换为目标求解器原生输入文件（严禁篡改物理参数）。"""

    @abstractmethod
    def run(self, case_bundle_dir: Path, native_work_dir: Path, run_dir: Path, *, timeout_s: float | None = None):
        """执行求解，采集墙钟、峰值显存/内存、退出码与原生日志写入 native_raw/ 与 cost.json。"""

    @abstractmethod
    def export_standard_trajectory(self, case_bundle_dir: Path, native_work_dir: Path, run_dir: Path) -> Path:
        """逐帧写入 standard_trajectory/，含统一 t_s、x 和可选 active_fluid 等。"""

    def run_audit(self, case_bundle_dir: Path, native_work_dir: Path, run_dir: Path) -> dict:
        """默认计算碰撞四面体端点 det F。原生实现独立回放所有接受段。"""
```

### 3.3 `REIMPL/` 盘点与接入流程（供有 `REIMPL/` 的机器执行）
由于当前本地工作区不含 `REIMPL/`，在 `lab-gpu` 等存有 `REIMPL/` 的机器上按以下三步无痛接入：
1. **自动盘点**：扫描 `REIMPL/` 各子目录的语言、入口脚本/可执行文件、依赖环境、输入格式（OBJ/MSH/JSON/PLY/自定义脚本）与输出格式，生成 `docs/reimpl_inventory.md` 与 `local_paths.json`。
2. **编写轻量 Adapter**：实现上述 5 个方法，把 `case_bundle` 的粒子、四面体和参数映射为基线输入，再将输出逐帧写入 `standard_trajectory/`。
3. **接入烟雾测试**：每个新基线在最小兼容算例（如 `g1_cube_to_sphere` / `g1_sessile_drop` / `g3_wet_soft_balls_collision` 的 `base` 档前 20 步）跑通端到端 `run → audit → measure → preview → compare`，确认产出目录与 `sphipc_cuda` 完全同构。
