# `scripts/` 目录说明

本目录按用途划分通用工具、专题实验后处理/渲染脚本及历史归档脚本。所有脚本均建议从仓库根目录使用虚拟环境 Python 执行（例如 `python scripts/common/collect_native_diagnostics.py ...`）。

## 目录导航

外部基线另有 [CPS 历史检查点与时间步复核](cps/)、[PeriDyno 自由面统计](peridyno/)、[Sticky IPC 法向黏附扫描](sticky_ipc/)。各自的调用示例和硬件依赖见[基线能力表](../docs/guides/benchmarks.md#31-求解器与外部基线能力对比)中的实跑报告。

[Qiao 静滴公式与受控对照](qiao/)和 [Probst 单相自由面](probst/)使用共同 IR。[球间毛细力参考](bridge_reference/)与 [libWetCloth 作者场景](wetcloth/)单独报告，入口见[证据表](../docs/reports/baseline_evidence.md)。

单组比较由 [archive_comparison.py](common/archive_comparison.py) 归档。换机先用 [verify_delivery.py](common/verify_delivery.py) 的 `--inputs-only` 模式从仓内算例重建并核对输入。提供原始运行目录后，同一工具可复查轨迹、三档输入和离线资产，重算逐臂清单、初态核验表和总计，见[使用示例](../docs/reports/dec12.md#如何复查)。

| 目录 | 定位 | 主要脚本 |
|---|---|---|
| `common/` | **通用工具与逐帧复核** | `collect_native_diagnostics.py` 汇总原生计时，`archive_comparison.py` 归档已核验批次的图板、曲线、审计和 Review。`verify_coating_inventory.py` 复核涂层互斥标签，`check_crown_events.py` 追踪断滴，`check_projections.py` 核对杯底平面交点和干板遮挡 |
| `wet_contact/` | [湿接触消融](../docs/reports/baseline_evidence.md#湿接触消融) | `area_work.py` 核验夹持反力与润湿功，`strip_sweep.py` 和 `strip_report.py` 生成并汇总双片受控扫描，`lagged_surface.py` 独立构建 CPU 滞后力对照 |
| `group4/` | **Group 4 海绵挤水与浮鸭专题**（V1 & V2） | `g4_sponge_render.py` / `g4_sponge_v2_render.py`（Mitsuba 3 材质渲染）、`g4_sponge_verify_review.py`（Review 序列校验）、`g4_sponge_v2_readings.py`（排液与双鸭读数）、`g4_sponge_contacts.py` / `g4_sponge_drainage.py` / `g4_sponge_head_wetting.py`、`g4_sponge_pilots.py` / `g4_sponge_v2_pilots.py` / `g4_sponge_v2_pore_geometry.py` |
| `jeske23/` | **Jeske 2023 外部基线对齐专题** | `summarize_jeske23.py`（指标汇总）、`measure_jeske_alignment.py`（双向物性对齐测量）、`render_jeske_alignment.py`（对比图板与视频绘制）、`measure_extensions.py`（长窗链节、收口及外部槽位收支）、`extension_sections.py`（两种后端的正交截面） |
| `archive/` | **历史表面能选型与早期门控脚本** | `probe_surface_window.py`、`phase3_cpu_gate.py`、`profile_phase2r1.py`、`summarize_surface_windows.py`、`surface_followup/`（用于复查早期材料标定与 CPU 牛顿验收，不参与日常算例运行） |

## 离线材质渲染工具说明

`group4/` 下的 `g4_sponge_render.py` 与 `g4_sponge_v2_render.py` 依赖 `mitsuba`、`drjit`、`PyMCubes` 以及可选的 `oidnDenoise` 降噪程序。为避免污染主 `.venv`，建议将这些离线渲染依赖安装在仓外目录（如并列的 `../tools/`），运行时通过 `PYTHONPATH` 与 `--oidn` 传入即可：

```powershell
$env:PYTHONPATH = (Resolve-Path ..\tools\mitsuba_render_lib).Path
.\.venv\Scripts\python.exe scripts\group4\g4_sponge_v2_render.py <source_run> <out_dir> --oidn ..\tools\oidn-2.5.1\bin\oidnDenoise.exe
```
