# 对撞射流延窗复测

2026-12-12。两组同窗对照均已跑满。**流体链的第二片正交叶在 CUDA 上从 152.1 ms 持续至 216 ms，Jeske23 较早出现，中间有一段时间达不到宽比判据。水钟在两边都于空中收成实心液股，Jeske23 末梢随后再次张成空心环。** 两条 CUDA 轨迹逐接受段独立几何审计均为 0/0/0，出生净空失败为 0。

保留旧的 `reference`、`long_high`、`long_t12000` 和 `jeske_water_bell_deep`。新套件各用一个臂，两方读取同一份已体检的几何、入口、粒径、物理外钟、流出盒和镜头。从空域重跑，未复用旧检查点。两个套件的 base / standard / fine 均已通过 `suite verify` 和原生初态体检。下文跨方法统计使用共同的外步端点，含初态，末窗取最后 20% 的物理时长。

| 套件 | 算例与臂 | 旧窗 → 新窗 | 旧底界 → 新底界 | 配对档位 |
| --- | --- | --- | --- | --- |
| [jeske_chain_extended](../../suites/jeske_chain_extended.json) | [jeske_fluid_chain](../../cases/g2_jeske23/jeske_fluid_chain.py) · `extended` | 135 → 216 ms | −96 → −225 mm | standard，480 × 0.45 ms |
| [jeske_bell_extended](../../suites/jeske_bell_extended.json) | [jeske_water_bell](../../cases/g2_jeske23/jeske_water_bell.py) · `extended_high` | 120 / 240 → 336 ms | −48 / −120 → −336 mm | base，280 × 1.2 ms |

## 流体链

[旧窗](baseline_jeske23_setup.md) 的 9 粒宽入口只见首叶，Jeske 13 粒宽辅助臂在末段 31/31 帧检出第二叶。加深、延长后，Jeske 9 粒宽仍只有一片叶。本次正式配对选用 13 粒宽入口。两股斜向射流的夹角为 90°，速度均为 0.6 m/s，喷口半径 3.825 mm。下游恢复到参考场景的 10 个长度单位，X/Z 边界仍为 ±26 mm。CUDA 采用 γ = 0.072 N/m、ν = 10⁻⁶ m²/s，Jeske 沿用经验张力 9000、表面黏性 0.0075。

[探针](../../src/sphbench/probes_group2.py) 保留旧的判定阈值。在名义交汇面 Y = −14.70 mm 以下，按 1.65Δx 邻域选出含双口粒子的最大连通体，沿下落方向每 3Δx 分带。每带至少 12 粒，宽度为对应坐标的 P90 − P10 + Δx。相邻两带都满足宽比 ≥1.5 才确认该方向，沿 Z、X、Z 交替计数。第二叶深度取确认 X 向的第二带上界到交汇面的距离。缺测留空，持续时间按连续命中首末帧之差计算。

| 求解器与档位 | 粒距 mm | 外步 ms | 全窗第二叶帧 | 末窗第二叶帧 | 末窗最大连通混合液片 Z 跨度中位 mm |
| --- | ---: | ---: | ---: | ---: | ---: |
| CUDA standard | 0.5885 | 0.450 | 143/481 | **97/97** | 22.74 |
| Jeske standard | 0.5885 | 0.450 | 209/481 | 64/97 | 20.77 |
| Jeske base | 0.8500 | 0.675 | 0/321 | 0/65 | 18.81 |
| Jeske fine | 0.4500 | 0.3375 | 152/641 | 36/129 | 23.54 |

CUDA 在 135 ms 仍只有首叶。第二叶首次检出在 (151.65, 152.10] ms，确认深度 135.93 mm。此后连续 143 个外步端点达标，持续 63.9 ms。第一次流出发生在 187.2 ms，比首次检出晚 35.1 ms。末窗确认深度中位数 107.69 mm，范围 102.39–112.98 mm，整段都在旧流出盒之外。**旧时间和旧下界分别截掉了第二叶的出现与位置。**

Jeske standard 的第二叶从 99.00 到 163.80 ms 连续可辨，164.25–187.20 ms 宽比不足，187.65–216.00 ms 再次检出。末窗有效帧的确认深度中位数为 54.73 mm，范围 51.20–65.32 mm。第三叶只在 4 帧短暂达标。旧窗恰好结束在第一次连续命中期间。

![216 ms 两组液叶的正交投影和三个 XZ 截面](extended_jeske/jeske_fluid_chain_sections.png)

**216 ms 的两片叶可以直接从横截面辨认。** 近景将纵向范围裁到 −164 至 5 mm。横截面水平为 X、竖直为 Z，均取 3Δx 厚的真实粒心。A 取第一片叶的 Z 向最宽带，C 取首次连续 X 向达标区间的 X 向最宽带，图中的 Y 是带中心，区别于探针所报的确认深度。

- A 带的宽度 X × Z 分别为 CUDA 2.82 × 19.65 mm、Jeske 3.12 × 16.95 mm。Jeske 的 ZY 投影有多个开孔。B 带固定在 Y = −63.25 mm，Jeske 中央 |Z| ≤ Δx 区域只有 0/354 粒，分为两侧粗股。CUDA 在此处有 17/385 粒，仍有薄层跨过中线。
- C 带两组都转为 X 向展宽。CUDA 在 Y = −133.86 mm 处宽 7.38 × 4.00 mm，Jeske 在 −79.14 mm 处宽 7.44 × 4.56 mm。两者最大宽度接近，但 CUDA 有连续 19 带达到 X 向宽比阈值，Jeske 有 3 带，分别覆盖约 33.54 和 5.30 mm 轴向长度。

Jeske fine 采用原参考文件中的 17 粒宽入口，最早于 128.59 ms 检出第二叶，最长连续区间只有 16.88 ms。末窗确认深度中位 140.40 mm。加密时外步同步减小，每外步名义入流小于 0.5Δx，跨档差异含时间离散影响。当前证据支持 CUDA 在本次末窗持续出现第二叶。Jeske 存在间歇，第二叶的位置和持续时间也对分辨率敏感，不能据此宣称两个方法均达到稳态或网格收敛。

[流体链六时刻图板](dec12/jeske_chain_extended/comparison_keyframes.png) · [曲线](dec12/jeske_chain_extended/comparison_curves.png) · [逐帧 CSV](dec12/jeske_chain_extended/curves.csv) · [全精度表](dec12/jeske_chain_extended/comparison_table.csv) · [哈希及本地序列索引](dec12/jeske_chain_extended/index.json)

## 水钟

[旧长窗高黏对照](baseline_jeske23_long_window.md) 中，CUDA 和 Jeske 分别在 226.8、228.0 ms 接近 Y = −120 mm 底界。沿用该报告以最宽环半径对齐的参数，CUDA 的 γ = 0.22 N/m、ν = 10⁻⁴ m²/s，Jeske 的经验张力为 12000、表面黏性为 0.05。入口仍按中心动压配平，上、下口速度大小分别为 0.617335、0.882665 m/s，X/Z 范围保持 ±60 mm。将历史 CUDA 轨迹 225.6 ms 时各粒子的位置和速度按重力自由落体外推至 336 ms，最低约 −334 mm，故取 −336 mm 底界。这些跨方法系数仅沿用[历史对齐方法](baseline_jeske23_alignment.md)，未标定为相同的流变材料。

原下游环只统计 r > 1.2 倍喷口半径的液体。为区分空心液幕与实心下游液股，新增了**轴心填实**判据。先检出与撞击区相连的最宽环，再在同一双来源连通体上，取环下方、低于下喷口背面至少 Δx、距底界至少 2Δx 的液体。每 2Δx 一带，每带至少 12 粒、12 个方位至少占 9 个。各合格带径向中位数的最小值为喉半径。连续两带都满足以下条件时，以首对合格带的分界面报告填实 Y。

- 径向中位数不超过最宽环半径的一半。
- 至少 3 粒位于轴心一个粒距内。
- 将该带粒心投影到 XZ，在半径 2Δx 的中心圆盘按 Δx/2 采样，每个测点到最近粒心投影的距离都 ≤1.1Δx。

| 求解器 | 首次填实区间 ms | 首次填实 Y mm | 此时最低粒距底 mm | 末窗最宽环 / 喉半径中位 mm | 末帧填实 Y mm | 末帧最低粒距底 mm |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| CUDA | (226.8, 228.0] | −100.98 | 216.55 | 17.88 / 3.04 | −91.38 | 6.85 |
| Jeske | (247.2, 248.4] | −86.58 | 189.25 | 16.21 / 3.10 | −115.38 | 23.12 |

**两边首次检出填实后均持续到 336 ms**，CUDA 连续 108.0 ms，Jeske 连续 87.6 ms。末窗均为 57/57 帧。最低粒子从未进入距新底界 2Δx 以内，两组全窗均无流出。每一时刻取最上游的一处合格截面，不能由此推断下游整段或钟侧处处无孔。

![240 与 336 ms 水钟纵剖面、固定高度横截面与末梢放大图](extended_jeske/jeske_water_bell_sections.png)

图中 XY 纵剖面取 |Z| ≤ Δx，XZ 横截面取标线高度上下各 Δx，圆圈标出距轴 Δx 的范围。A、B 在同一高度 Y = −115 mm。240 ms 时 CUDA 中心有 8/349 粒，Jeske 仍是空心的 0/445 粒。336 ms 时两组分别为 7/123、6/157 粒。

**局部收口后，末梢形态仍然不同。** C 带位于 Y = −300 mm。CUDA 的末梢呈液团，中心 6/379 粒，最近粒心距轴 0.33 mm。Jeske 的 XY 切面在此处再次分开，中心 0/784 粒，最近粒心距轴 6.20 mm。XZ 截面的 24 个方位都有液体，784 粒按 1.65Δx 三维邻域构成一个连通体。切面里分开的两缕是再次张开的环的两侧，不能读作两股已断离的液柱。[两例截面原始数据](extended_jeske/sections.csv)

[水钟六时刻图板](dec12/jeske_bell_extended/comparison_keyframes.png) · [曲线](dec12/jeske_bell_extended/comparison_curves.png) · [逐帧 CSV](dec12/jeske_bell_extended/curves.csv) · [全精度表](dec12/jeske_bell_extended/comparison_table.csv) · [哈希及本地序列索引](dec12/jeske_bell_extended/index.json)

## Jeske 分辨率与时序补充

![链例同一时刻的两个正交投影和水钟两个时刻的同截面粒心](extended_jeske/particles.png)

![Jeske 流体链叶片计数、第二叶位置与水钟环径和喉径时序](extended_jeske/windows.png)

## 成本与审计

### 单卡 CUDA

RTX 4090，求解器提交 `a2290ee`。墙钟取适配器求解时长，不含离线测量与渲染。峰值显存取原生追踪的设备分配。Newton 统计只包含接受段。

| 工况 | 墙钟 s | 峰值显存 / RAM MiB | 峰值活跃粒 | 出生 − 流出 = 末态 | 接受 / 拒步 | Newton 总计 / 中位 / 最大 | 质量残差 kg |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 流体链 standard | 2,957.297 | 6,575.76 / 549.27 | 49,706 | 57,169 − 11,306 = 45,863 | 481 / 1 | 14,918 / 30 / 68 | 4.22 × 10⁻¹⁵ |
| 水钟 base | 1,005.781 | 3,466.77 / 350.63 | 28,745 | 28,745 − 0 = 28,745 | 281 / 1 | 12,110 / 44 / 76 | 3.35 × 10⁻¹⁴ |

流体链第 224 外步、水钟第 101 外步各触及一次 Newton 迭代上限，二分后正常完成。含拒步的联合线性化次数分别为 14,998、12,190。原生独立回放覆盖全部 762 个接受段，两组流固 CCD、固固 CCD 和四面体连续翻转失败计数均为 0/0/0，出生净空失败数为 0。两例只有固定喷口，四面体数为 0，顶层翻转项记 N/A。两组的单粒质量变化均为 0，整数粒数收支闭合，浮点累加残差如表，原生质量审计通过。

### Jeske23 CPU

SPlisHSPlasH 3.0.0，FP32，4 个 OpenMP 线程。墙钟为适配器记录的原生求解时长，内存为工作进程峰值。三类迭代分别为压力、散度和表面项。各类迭代达到上限次数均为 0，日志无警告或错误。该后端没有原生二分拒步与显存读数。

| 工况 | 原生子步 | 墙钟 s | 峰值 RAM MiB | 峰值活跃粒 | 出生 + 回流 − 流出 = 末态 | 最高迭代 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 流体链 base | 1600 | 16.375 | 67.97 | 19,417 | 21,114 + 0 − 3,397 = 17,717 | 12 / 20 / 2 |
| 流体链 standard | 1440 | 60.063 | 104.73 | 53,895 | 60,554 + 0 − 13,932 = 46,622 | 18 / 21 / 4 |
| 流体链 fine | 1920 | 206.640 | 167.88 | 109,808 | 129,600 + 400 − 37,146 = 92,854 | 22 / 21 / 4 |
| 水钟 base | 2240 | 24.437 | 78.75 | 29,049 | 29,049 + 0 − 0 = 29,049 | 9 / 4 / 2 |

[独立回放](../../scripts/jeske23/measure_extensions.py) 按原生出生序号重建每个外层端点的流出盒内集合，与标准轨迹的活跃数、新生数和单粒质量核对，并对照原生子步发射日程。两口均按额定层数发满，质量账本误差均为 0 kg。喷口几何按有限棱柱外壳减内孔检查，阈值 10⁻⁶Δx，各端点落在壁内的粒子帧合计 0。Jeske 的几何结论仅覆盖外层采样端点，连续 CCD、四面体翻转和原生出生净空均记 N/A。[逐帧读数](extended_jeske/endpoints.csv) · [身份、系数、成本、事件区间与 SHA-256](extended_jeske/index.json)

回流只出现在 fine 流体链。SPlisHSPlasH 在复用槽位前仍可推进域外粒子。第 594 个外步（200.475 ms）首次记录到 2 粒从下界外返回，至终点涉及 328 个原生序号、400 次返回。标准轨迹每次进域都标为激活，账本将同一序号的再入与喷口新生分开。靠近流出界的晚期结构可能受这一边界行为影响。

### 实际供液差异

同包固定了口径和速度。Jeske 在子步执行发射，CUDA 在外步边界核对格点占用，发射时钟及门口已有液体会影响实际通量。独立按各自原生时钟复算后，流体链 CUDA 两口分别发出 28,616/30,140、28,553/30,140 粒，合计 94.84%，Jeske 为两口各 30,277/30,277。水钟 CUDA 上下口分别发出 11,807/11,937、16,938/17,043 粒，合计 99.19%，Jeske 为 11,937/11,937、17,112/17,112。两组 CUDA 均无整层缺发。上述形态差异包含供液与各方法材料模型的影响，不能单独归因于某一个表面张力系数。

## 复现

在已按[安装说明](baseline_jeske23_setup.md) 配置插件和 wheel 的仓库根执行。每组由 `suite verify` 生成同一份不可变包，再按求解器逐个运行。命令未设置中止时限。

```powershell
$bench = '.\.venv\Scripts\bench.exe'
$env:OMP_NUM_THREADS = '4'
$env:OPENBLAS_NUM_THREADS = '1'
$runs = @()
foreach ($suite in 'jeske_bell_extended','jeske_chain_extended') {
    foreach ($level in 'base','standard','fine') {
        $batch = & $bench suite verify $suite --resolution $level --runs-root runs/dec12
        $spec = (Get-Content "$batch/suite_manifest.json" -Raw | ConvertFrom-Json).definition
        if ($suite -eq 'jeske_bell_extended' -and $level -ne 'base') { continue }
        $bundle = Join-Path $batch "bundles/$($spec.baseline_arm)"
        $jeske = & $bench run $bundle --solver jeske23 --no-preview --runs-root $batch
        $runs += $jeske
        if ($suite -eq 'jeske_chain_extended' -and $level -ne 'standard') { continue }
        $cuda = & $bench run $bundle --solver sphipc_cuda --no-preview --runs-root $batch
        $runs += $cuda
        .\.venv\Scripts\python.exe scripts/common/archive_comparison.py $batch $jeske $cuda --target "docs/reports/dec12/$suite" --remeasure
    }
}
.\.venv\Scripts\python.exe scripts/jeske23/measure_extensions.py @runs --out docs/reports/extended_jeske
```

本地批次为 `runs/dec12/jeske_chain_extended/20261211T230335Z_2f498ba9` 与 `runs/dec12/jeske_bell_extended/20261211T230234Z_8e3ad84d`。两组同窗视频、原始轨迹与 Review 保存在批次目录，具体运行路径及视频哈希见上方两份配对索引。流体链每种方法各有 481 个 Review 端点，水钟各 281 个，均含 PLY、喷口 OBJ 与序列清单。已按 `--with-tets` 导出，体单元数为 0，无四面体 VTU。
