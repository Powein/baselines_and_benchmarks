# 低复杂度新算例和延窗复测

2026-12-12 · RTX 4090 · [画面与剖面复核](dec12_visual.md) · [三档输入核验](dec12/verification.csv) · [逐条成本、审计和本地路径](dec12/runs.csv)

本轮覆盖 6 个新算例和 7 个复测算例。溃坝分为宏观和微尺度两个独立套件。正式动力学结果以表中指定档位为准。另在 base、standard、fine 重新构包，42 批、162 份输入均通过受控差异检查和原生初态体检，初始活跃接触数和自由节点接触力均为零。这个检查只能验证输入，未做三档全套收敛研究。

## 哪些画面最能说明问题

| 物理问题 | 观察到的变化 | 判断边界 |
| --- | --- | --- |
| [干板撞滴](low_complexity_drops.md) | 疏水刚板整滴弹离，厚软垫首次回缩峰高降低 41.8%，亲水刚板留下铺展液层 | 薄垫试算反而抬高反弹，差值依赖厚度和回弹时序 |
| [椭球滴](low_complexity_drops.md) | 水和双倍张力分别完成 2 和 3 个周期，周期均值从 35.65 降至 23.60 ms | 高黏和零张力未见完整振荡。两组实测周期比小振幅理论长 78.3% 和 66.9% |
| [重球浮沉](low_complexity_drops.md) | 疏水重球在凹形液面漂浮，亲水球和零张力球没入水中 | 亲水球底部仍有 0.311 mm 净空，第二轮更换池底也未稳定落底 |
| [倒挂双片](low_complexity_soft.md) | 亲水臂弯折，16.0、16.4 ms 触发固固 IPC。疏水和零张力臂没有吸合 | 自由端随后夹入液体，未持续贴合 |
| [溃坝与挡板](low_complexity_soft.md) | 宏观软板在 112 ms 偏折 3.865 mm，步长加倍后降为 2.851 mm。微尺度亲水和疏水臂末态高处挂液约 14.16 和 0.244 mg | 能看清挂液差异，缺少持续阻碍回弹的证据 |
| [湿沾拾取](low_complexity_soft.md) | 亲水和高黏臂悬吊到 100 ms，疏水和零张力臂脱手 | 液桥共享的液量不能归入上板独占量，未测得断桥后上板独占残液 |
| [毛细管](extended_groups.md) | 亲水中管越过原 60 ms 窗口，在 100.5 ms 达峰，320 ms 收至 Jurin 高度的 99.1% | 疏水中管只到 80.1% |
| [涂层互换](extended_groups.md) | 保留 130 ms 压拉行程，零重力时软板、刚板互换涂层都使上板留液率从 0% 变成 100% | 在此工况液体整团转移。结果不能直接外推到原重力实验 |
| [液冠](extended_groups.md) | 标准水、低张力分别在 15.5、40.25 ms 达峰。84 ms 可见回落和二次断滴 | 大量液体翻过杯沿，杯下悬挂的水股有连续绕行路径 |
| [锥帽水钟](extended_groups.md) | 67.2 ms 内标准水和高张力均回拢，高张力先抵轴 | 标准水侧壁仍有开孔，单一收缩比不能证明无孔闭钟 |
| [包膜软球](extended_groups.md) | 150 ms 内稀膜与 90° 臂分别在 104.6 和 62.6 ms 首次持续分离，事件恢复系数 0.0696 和 0.2526。干球为 0.6987 | 稠膜回拢后仍连桥，未给自由恢复系数。首轮 90° 臂断桥早了 3.8 ms |
| [流体链](extended_jeske.md) | standard 入口下，两边都能看到第二片正交叶。末窗 CUDA 检出 97/97 帧，Jeske23 为 64/97 帧 | Jeske23 首叶有孔，第二叶间歇出现，跨分辨率尚不稳定 |
| [对撞水钟](extended_jeske.md) | 底界加深到 −336 mm 后，CUDA 和 Jeske23 分别在 228.0 和 248.4 ms 首次填实轴心，至 336 ms 均无流出 | Jeske23 末梢再次张成空心环。轴心填实不等于气密 |

![软球液桥从细丝到断开，包含两个臂的最后连通帧](dec12/visual/ball_breakup.png)

## 正式批次及文件

各表和曲线使用相同的物理时钟。图板、曲线、逐帧 CSV、全精度表与回放索引均在下表。两组对撞射流的外部求解器成本另计。对比影片、未舍入的 Markdown 表、标准轨迹及逐臂 Review 二进制序列保留在本地。

**54 条 CUDA、2 条 Jeske23 同窗轨迹都跑到登记终点。** [机器可读总计](dec12/totals.json)中汇总了完整窗口、接受段、拒步及文件数量。主表不计试算和单独加密的外部轨迹。

| 对照 | 分辨率 | 窗口 ms | CUDA 臂 | 原生墙钟合计 s | 查阅证据 |
| --- | --- | ---: | ---: | ---: | --- |
| 倒挂双片 | base | 100 | 5 | 158.38 | [图板](dec12/g3_elastocapillary_clumping/comparison_keyframes.png) · [曲线](dec12/g3_elastocapillary_clumping/comparison_curves.png) · [时序](dec12/g3_elastocapillary_clumping/curves.csv) · [全表](dec12/g3_elastocapillary_clumping/comparison_table.csv) · [索引](dec12/g3_elastocapillary_clumping/index.json) |
| 宏观溃坝 | base | 400 | 4 | 187.49 | [图板](dec12/g3_dam_baffle/comparison_keyframes.png) · [曲线](dec12/g3_dam_baffle/comparison_curves.png) · [时序](dec12/g3_dam_baffle/curves.csv) · [全表](dec12/g3_dam_baffle/comparison_table.csv) · [索引](dec12/g3_dam_baffle/index.json) |
| 微尺度湿态溃坝 | base | 160 | 3 | 278.42 | [图板](dec12/g3_dam_baffle_wet/comparison_keyframes.png) · [曲线](dec12/g3_dam_baffle_wet/comparison_curves.png) · [时序](dec12/g3_dam_baffle_wet/curves.csv) · [全表](dec12/g3_dam_baffle_wet/comparison_table.csv) · [索引](dec12/g3_dam_baffle_wet/index.json) |
| 湿沾拾取 | base | 100 | 5 | 537.08 | [图板](dec12/g3_wet_pickup/comparison_keyframes.png) · [曲线](dec12/g3_wet_pickup/comparison_curves.png) · [时序](dec12/g3_wet_pickup/curves.csv) · [全表](dec12/g3_wet_pickup/comparison_table.csv) · [索引](dec12/g3_wet_pickup/index.json) |
| 重球浮沉 | base | 120 | 3 | 406.02 | [图板](dec12/g3_heavy_floater/comparison_keyframes.png) · [曲线](dec12/g3_heavy_floater/comparison_curves.png) · [时序](dec12/g3_heavy_floater/curves.csv) · [全表](dec12/g3_heavy_floater/comparison_table.csv) · [索引](dec12/g3_heavy_floater/index.json) |
| 干板撞滴 | base | 72 | 5 | 525.50 | [图板](dec12/g3_drop_impact/comparison_keyframes.png) · [曲线](dec12/g3_drop_impact/comparison_curves.png) · [时序](dec12/g3_drop_impact/curves.csv) · [全表](dec12/g3_drop_impact/comparison_table.csv) · [索引](dec12/g3_drop_impact/index.json) |
| 自由椭球滴 | base | 96 | 4 | 175.66 | [图板](dec12/g1_oscillating_drop/comparison_keyframes.png) · [曲线](dec12/g1_oscillating_drop/comparison_curves.png) · [时序](dec12/g1_oscillating_drop/curves.csv) · [全表](dec12/g1_oscillating_drop/comparison_table.csv) · [索引](dec12/g1_oscillating_drop/index.json) |
| 零重力涂层互换 | base | 130 | 5 | 181.81 | [图板](dec12/g1_coating_swap/comparison_keyframes.png) · [曲线](dec12/g1_coating_swap/comparison_curves.png) · [时序](dec12/g1_coating_swap/curves.csv) · [全表](dec12/g1_coating_swap/comparison_table.csv) · [索引](dec12/g1_coating_swap/index.json) |
| 液冠 | base | 84 | 4 | 1324.67 | [图板](dec12/g2_droplet_crown_splash/comparison_keyframes.png) · [曲线](dec12/g2_droplet_crown_splash/comparison_curves.png) · [时序](dec12/g2_droplet_crown_splash/curves.csv) · [全表](dec12/g2_droplet_crown_splash/comparison_table.csv) · [索引](dec12/g2_droplet_crown_splash/index.json) |
| 毛细管 | base | 320 | 5 | 3054.55 | [图板](dec12/g1_capillary_tube/comparison_keyframes.png) · [曲线](dec12/g1_capillary_tube/comparison_curves.png) · [时序](dec12/g1_capillary_tube/curves.csv) · [全表](dec12/g1_capillary_tube/comparison_table.csv) · [索引](dec12/g1_capillary_tube/index.json) |
| 锥帽水钟 | base | 67.2 | 5 | 2965.00 | [图板](dec12/g2_water_bell/comparison_keyframes.png) · [曲线](dec12/g2_water_bell/comparison_curves.png) · [时序](dec12/g2_water_bell/curves.csv) · [全表](dec12/g2_water_bell/comparison_table.csv) · [索引](dec12/g2_water_bell/index.json) |
| 包膜软球 | standard | 150 | 4 | 8876.64 | [图板](dec12/g3_wet_soft_balls_collision/comparison_keyframes.png) · [曲线](dec12/g3_wet_soft_balls_collision/comparison_curves.png) · [时序](dec12/g3_wet_soft_balls_collision/curves.csv) · [全表](dec12/g3_wet_soft_balls_collision/comparison_table.csv) · [索引](dec12/g3_wet_soft_balls_collision/index.json) |
| 正交流体链 | standard | 216 | 1 | 2957.30 | [图板](dec12/jeske_chain_extended/comparison_keyframes.png) · [曲线](dec12/jeske_chain_extended/comparison_curves.png) · [时序](dec12/jeske_chain_extended/curves.csv) · [全表](dec12/jeske_chain_extended/comparison_table.csv) · [索引](dec12/jeske_chain_extended/index.json) |
| 对撞水钟 | base | 336 | 1 | 1005.78 | [图板](dec12/jeske_bell_extended/comparison_keyframes.png) · [曲线](dec12/jeske_bell_extended/comparison_curves.png) · [时序](dec12/jeske_bell_extended/curves.csv) · [全表](dec12/jeske_bell_extended/comparison_table.csv) · [索引](dec12/jeske_bell_extended/index.json) |

## 成本与验收

原生求解器使用同一份 Release CUDA 可执行文件（P1 弹性、能量、梯度与真残差用 FP64，部分流体局部几何切线允许有界混合精度），提交 `a2290ee9`，完整 SHA-256 见[总计](dec12/totals.json)。基准仓库归档时含未提交的本批开发内容，以各臂输入哈希核验。54 条 CUDA 求解墙钟合计 **22,634.281 s**，约 6 小时 17 分。峰值跟踪分配 6,575.76 MiB，出现在 standard 流体链。该批作业在一张 RTX 4090 上逐臂运行。首轮软球试算期间同机有其他实验占用该卡，无法保证全程独占，计时仅供估算本批复现开销。

- **原生几何。** `--audit-material-geometry` 覆盖 25,619 个接受段。原生重放的流固 CCD、固固 CCD、四面体全段翻转失败数合计 **0/0/0**，各臂不适用的物理项保留 N/A。51 次拒步均经二分后完成。接受步的 Newton 计数合计 222,877，单步最大 80。各臂记录中位数和最大值，拒步另列。
- **质量与发射。** 44 条封闭含液轨迹活跃质量相对漂移为 0。7 条发射轨迹逐槽核对出生、流出与最终活跃数，收支相符，出生净空失败合计为 0。另有 3 条干态轨迹。原生和独立质量累加的最大绝对差为 3.35 × 10⁻¹⁴ kg。锥帽水钟的零张力臂有 553 粒流出，其中 549 粒越过侧界，4 粒越过底界，均记入收支。
- **外部对照。** Jeske23 的两次 CPU 求解用时分别为 60.063 s 和 24.437 s。按原生粒子编号核对出生、回流、流出和期末活跃数，两份账本误差为零，保存端点未发现喷口内部样本。该后端没有同等级的全段 CCD 证书。双方共用几何、输入包和外层物理时钟，发射实现、有效通量、材料模型及算力平台仍有差异。
- **离线资产。** 对照输入哈希、比较清单、逐帧时钟和视频解码帧数逐项匹配。14 段正式 MP4 合计 1,709 帧。所有正式轨迹均以 `--with-tets` 导出，逐外步核对 26,384 份 PLY、22,540 份 OBJ 和 12,852 份 VTU。干态的 PLY 只含空粒子集。
- **回归。** 常用环境装有 SPlisHSPlasH 等可选插件，隔离环境仅安装基准核心。在两边配置已有的 `SPHBENCH_W11_SOURCE`、`SPHBENCH_PERIDYNO_BIN`、`SPHBENCH_QIAO_BIN` 与 `SPHBENCH_STICKY_PYTHON` 后分别执行 `python -m pytest -q -rs`，均为 **241 通过，0 跳过**。外部运行时只用于相应的集成测试。本次没有改动原生求解器，未重跑 CTest。

## 如何复查

**换机核对输入。** 安装基准仓后在仓库根运行下列命令。命令只读仓内表格，在临时目录从当前算例代码重建三档输入，比较每批的受控差异与数组指纹，并逐臂核对正式档的 `case_sha256`。它不需要 GPU、原始轨迹或外部插件，也不执行原生初态体检。

```sh
python scripts/common/verify_delivery.py docs/reports/dec12 --inputs-only
```

**重跑一组。** 下例复现倒挂双片。先按[安装与路径配置](../guides/workflow.md#安装与路径配置)准备 CPU 初态体检和 CUDA 程序。保留新输出的运行编号与程序指纹。若代码已改变、只需原输入，也可用 `bench run <原运行目录>/case_bundle --solver sphipc_cuda --runs-root runs/replay` 单独重跑一臂。外部方法需按分项报告安装对应插件和程序。

```sh
bench suite verify g3_elastocapillary_clumping --resolution base --runs-root runs/replay
bench suite run g3_elastocapillary_clumping --resolution base --runs-root runs/replay --export-review --with-tets
```

**复查归档表格。** 以下命令的第二个位置参数可换成归档中的 `runs/dec12` 绝对路径。核对时无需移动归档，也无需将其设为新实验的输出位置。

在基准仓根目录使用已安装项目的 Python。只有仓内文件时，先运行 `python -m pytest -q tests/test_delivery.py` 核对归档副本、图板和 Git 换行规则。要重算三张总表，另需保留本机 `runs/dec12/` 下的套件批次、标准轨迹、原生诊断、Review、影片和 `matrix/` 下的三档输入。原始选批索引为 `matrix/matrix.json`（SHA-256 `cb1e8e79fa1688de3d35d12f3e30db94f43ad42bb8ce0ab4fb77b3acb43560dd`），不要用早期的 `first_matrix.json` 替换。

```sh
python scripts/common/verify_delivery.py docs/reports/dec12 runs/dec12 --jeske docs/reports/extended_jeske/index.json --extensions docs/reports/extended_groups/completed.csv
```

工具读取已有几何审计结果与 Jeske 出入口账本，不启动求解器。上面的命令检查三张表是否与重算一致。附加 `--out runs/dec12_rebuilt` 可在新目录生成三张表。重算依赖各批次索引，原表本身不参与计算。复核范围见[工作流](../guides/workflow.md#证据文件与交付核验)。

[逐条清单](dec12/runs.csv)的 `run` 是相对本仓库根目录的路径。该路径下有 `case_bundle/`、`native_raw/`、`standard_trajectory/`、`metrics.csv`、`audit.json` 和 `review_seq/sequence_manifest.json`。每个批次的 `compare/` 保留并排影片、回放时间、图板、曲线和完整的 MD/CSV。可以从本地 `runs/dec12/README.md` 直接打开。Review 包含初帧和全部外步端点，有相应几何时导出 PLY、OBJ、VTU，独立重放另覆盖外步内的二分接受段。

运行步骤见[工作流](../guides/workflow.md)，分项报告列出复现命令。在当前工作副本中，以下命令根据清单核对视频和逐臂 Review 的入口。

```powershell
$name = 'g3_wet_soft_balls_collision'
$index = Get-Content "docs/reports/dec12/$name/index.json" -Raw | ConvertFrom-Json
$batch = "runs/dec12/$name/$($index.batch_id)"
$movie = Join-Path $batch 'compare/comparison_side_by_side.mp4'
(Get-FileHash $movie).Hash -eq $index.gallery_sha256.'comparison_side_by_side.mp4'
foreach ($item in $index.runs) {
    $manifest = Join-Path $batch "$($item.run)/review_seq/sequence_manifest.json"
    (Get-FileHash $manifest).Hash -eq $item.sha256.'review_seq/sequence_manifest.json'
}
```

## 试算与复跑

主表只计本次正式时钟的完整轨迹。另保留[双片长度试验](dec12/g3_elastocapillary_clumping/strip_trials.json)、[椭球滴初次离散](dec12/g1_oscillating_drop/pilot.json)、[薄垫](dec12/g3_drop_impact_pilot/index.json)、[疏水池底](dec12/g3_heavy_floater_bed_pilot/index.json)、[42 ms 液冠](dec12/g2_droplet_crown_splash_pilot/index.json)、[60 ms 软球](dec12/g3_wet_soft_balls_collision_pilot/index.json)以及外部流体链的加密诊断。双片和重球两轮未满足的目标已保留原始诊断，未在求解器增设特例。

Windows 长路径曾使双片零张力臂初始化失败，短路径复跑成功。首轮软球稠膜写第 120 步检查点时路径达到 260 字符，日志到 24 ms，最后完整检查点为 18 ms，记为 [partial](dec12/g3_wet_soft_balls_collision_pilot/partial.json)。正式 150 ms 的四臂缩短路径后统一从初态重跑。
