# `scripts/` 目录说明

本目录按用途划分通用工具、专题实验后处理/渲染脚本及历史归档脚本。所有脚本均建议从仓库根目录使用虚拟环境 Python 执行（例如 `python scripts/common/collect_native_diagnostics.py ...`）。

## 目录导航

| 目录 | 定位 | 主要脚本 |
|---|---|---|
| `common/` | **通用工具**（所有算例通用） | `collect_native_diagnostics.py` — 汇总原生阶段步表、拒步原因与计时诊断 |
| `group4/` | **Group 4 海绵挤水与浮鸭专题**（V1 & V2） | `g4_sponge_render.py` / `g4_sponge_v2_render.py`（Mitsuba 3 材质渲染）、`g4_sponge_verify_review.py`（Review 序列校验）、`g4_sponge_v2_readings.py`（排液与双鸭读数）、`g4_sponge_contacts.py` / `g4_sponge_drainage.py` / `g4_sponge_head_wetting.py`、`g4_sponge_pilots.py` / `g4_sponge_v2_pilots.py` / `g4_sponge_v2_pore_geometry.py` |
| `jeske23/` | **Jeske 2023 外部基线对齐专题** | `summarize_jeske23.py`（指标汇总）、`measure_jeske_alignment.py`（双向物性对齐测量）、`render_jeske_alignment.py`（对比图板与视频绘制） |
| `archive/` | **历史表面能选型与早期门控脚本** | `probe_surface_window.py`、`phase3_cpu_gate.py`、`profile_phase2r1.py`、`summarize_surface_windows.py`、`surface_followup/`（用于复查早期材料标定与 CPU 牛顿验收，不参与日常算例运行） |

## 离线材质渲染工具说明

`group4/` 下的 `g4_sponge_render.py` 与 `g4_sponge_v2_render.py` 依赖 `mitsuba`、`drjit`、`PyMCubes` 以及可选的 `oidnDenoise` 降噪程序。为避免污染主 `.venv`，建议将这些离线渲染依赖安装在仓外目录（如并列的 `../tools/`），运行时通过 `PYTHONPATH` 与 `--oidn` 传入即可：

```powershell
$env:PYTHONPATH = (Resolve-Path ..\tools\mitsuba_render_lib).Path
.\.venv\Scripts\python.exe scripts\group4\g4_sponge_v2_render.py <source_run> <out_dir> --oidn ..\tools\oidn-2.5.1\bin\oidnDenoise.exe
```
