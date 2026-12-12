# Jeske et al. (2023) 上游原始场景

三份 JSON 按 Git blob 原样保存。场景来源是 InteractiveComputerGraphics/SPlisHSPlasH 的 `3.0.0` 标签，提交 `043c373094728d599f4b3999a043fe6520bae662`。上游复现页将其分别对应论文图 8 左、9 和 10。[固定版本源树](https://github.com/InteractiveComputerGraphics/SPlisHSPlasH/tree/043c373094728d599f4b3999a043fe6520bae662) · [Replicability](https://splishsplash.readthedocs.io/en/latest/replicability.html) · [作者论文页](https://vci.rwth-aachen.de/publication/0585/)

| 论文图 | 源仓路径 | SHA-256 |
|---|---|---|
| 8 左 | `data/Scenes/SurfaceTension_CoveredSphere_JWL+23.json` | `ffc78de5e02d6287f52cd0752a40f8097a0022e50ca8bbc9772d5182cc348710` |
| 9 | `data/Scenes/SurfaceTension_WaterBell_JWL+23.json` | `927a5b7f8e90b145c9974576a449bd0517bf670c73c7209f402c641f50b518c7` |
| 10 | `data/Scenes/SurfaceTension_FluidChain_JWL+23.json` | `23f91d17b706bc4600fba8e47ef51aa7121f62ecd025103e804536389a0bec72` |

包球显式引用 `../models/sphere.obj` 和 `../models/UnitBox.obj`。三个场景使用圆形发射器，模拟器另行加载源树中的 `data/emitter_boundary/EmitterCylinder.obj`。各自的网格尺寸和变换见[基线报告](../../../docs/reports/baseline_jeske23_setup.md)。相同目录还有七份 ZR2020 相关场景，文件名前缀均为 `SurfaceTension_`，其余部分依次为 `BoxHole_ZR2020`、`BreakDamZR2020`、`CoveredSphere_ZR2020`、`Crown_ZR2020`、`DoubleDroplet_ZR2020`、`NoGravCube_ZR2020` 和 `SnakeTestZR2020`。[上游场景目录](https://github.com/InteractiveComputerGraphics/SPlisHSPlasH/tree/043c373094728d599f4b3999a043fe6520bae662/data/Scenes)

## Upstream MIT license

```text
The MIT License (MIT)

Copyright (c) 2016 Jan Bender

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
