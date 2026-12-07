# 阶段 2 续轮的公式、量纲与复跑

唯一正式 Before 取 Phase 2R-1 的常规、双倍张力 CUDA 归档。A、B 仅作上一轮原因复核。四个新候选都从相同的 1,000 粒子方块与初速度出发，沿用各臂原输入、每步 0.25 ms、FP64、原 Newton 和原方程真残差判据，运行至 36 ms。每个候选的系数只在常规 γ 下标定一次。CPU 原生程序由基准仓脚本在忽略的运行目录中生成，求解器主仓使用提交 72740c6。基准目录、场景文件与 CUDA 均沿用原版本。[阶段 2 续拍板单](../surface_followup_gate.md) · [正式基线](../phase2r1_group1_baseline.md) · [上一轮 CPU 同公式对照](../surface_gate/README.md#核查)

## 保守力与搜索方向

D90、D94、S90 使用 $D_i=1-n_i/n_0$、$u_i=\max(D_i-0.05,0)$ 和 $E_{lg}=\sum_i\gamma c_A(V_i/\Delta x)(\sqrt{u_i^2+\epsilon^2}-\epsilon)$，其中 $\epsilon=0.05$。死区边界上的一阶导数连续且为零。前两组固定 $R=3\Delta x$ 只改变互斥截断，D90 与 S90 固定 $r_c=0.90\Delta x$ 对照 $R=3$ 与 $2.5\Delta x$。原 50 kPa 互斥势及其增量功使用同一截断。亏缺、梯度和原外函数切线的开销仍随粒子数与邻居数的乘积增长。

P90 是单一的紧支撑保守成对势，$R=2\Delta x$，$q=r/R$，$h=(1-q)_+$。对每个无序液体对，$E_{ij}=\gamma c_A (\bar V_{ij}/\Delta x)\psi(q)$，其中 $\bar V_{ij}=2V_iV_j/(V_i+V_j)$。支撑内 $\psi(q)=-h^3[(1-q_*)/3-(2-q_*)h/4+h^2/5]$，导数为 $\psi'(q)=q(q-q_*)(1-q)^2$，支撑外能量与导数均为零。$q_*=0.64639950$ 由无应变简单立方点阵上的零成对维里条件唯一给出，即 $\sum q^2(q-q_*)(1-q)^2=0$，求和只含支撑内邻居。原短程互斥取 $0.90\Delta x$。该探针直接累加成对能量及解析梯度，每对至多提供一行正径向曲率用于搜索，沿用原线搜索与真残差。两类势的 $c_A$ 乘在各自的无量纲势上。[死区与成对 CPU 实验构建](../../../scripts/archive/surface_followup/build_cpu.py) · [成对势](../../../scripts/archive/surface_followup/pair.inc)

## 允许粒子松弛的平面标定

以 $\Delta x$ 与 $\gamma\Delta x^2$ 为长度和能量单位，常规水滴的 $\Delta x=0.4$ mm、$\gamma=0.072$ N/m。取 $2\times2\times10$ 个粒子构成的横向周期液层和同粒子数、三向周期的体相参照。分层错位并加入固定种子扰动，各粒子可沿三个方向松弛。自由液层上下表层的**平均**法向坐标只随盒子仿射伸缩，各粒子可相对层均值变形。加上两侧合计一个标称层间距，液层厚度为 $10\Delta x$。同一材料体积下施加 $F(s)=\mathrm{diag}(e^{s/2},e^{s/2},e^{-s})$，$s=\log(A/A_0)$。

在松弛局部极小值处取 $\gamma_{\rm flat}=\partial_s(E_{\rm slab}-E_{\rm bulk})/(2A_0)$。系数令 $\gamma_{\rm flat}/\gamma=1$，其中包含压缩、短程互斥与候选液气项的总功，分母的 2 对应两个自由平面。另在 $s=\pm10^{-4}$、$\pm3\times10^{-5}$ 四个状态分别重新松弛，以总能中心差分复核。四组的差分比值与 1 的最大偏差为 $2.1\times10^{-6}$。这是固定体积与有限横向周期下的一支局部解。36 ms 自由滴可自行改变密度和形态，提供独立的机械验证。[总功、分项与收敛余量](planar.csv) · [周期能量](../../../scripts/archive/surface_followup/cell.cpp) · [松弛与标定](../../../scripts/archive/surface_followup/calibrate.py)

## 自由滴的测量口径

- 压差沿用半径 $0.5R_{\rm eq}$ 球内的键段分数维里，$R_{\rm eq}$ 由总质量和参考密度给出。每条键的端点源按各自的亏缺分账。核心激活率按粒心 $r<3.1\Delta x$ 统计，核外活跃源也可通过穿过球面的键贡献核心压力。三组死区末帧的内部激活率均为零。A、B 复算分别为 47.27%、60.33%，来自 $D<0.05$ 源的分压为 −76.495、−204.113 Pa，占其负表面压的 99.54%、99.95%。[逐项结果](drops.csv)
- 表皮统计要求**两个端点**均在 $r>4.5\Delta x$ 且键长小于实际互斥截断。按键中点径向分解，将排斥力与键长乘积的切向部分除以 $4\pi R_{\rm eq}^2$。A、B 常规滴有 1,465、1,542 对，切向量为 0.04917、0.05547 N/m。表中另列扣去法向分量后的各向异性值。该切向分项与定容平面法标定的总张力分别测量。[实现及方向分解](../../../scripts/archive/surface_followup/drop.py)
- 外壳最近邻取 $r\ge0.8R_{\rm eq}$ 的中位数。CV 对 $2\le r/\Delta x\le5.6$、宽 $0.2\Delta x$ 的各球壳，先取粒心数除以壳体积，再算标准差与均值之比。球度按粒心凸包的面积和体积计算。S90 的末 9 ms 规则端点平均净压差为 55.78 / 114.27 Pa。成对势对应为 6.60 / 13.33 Pa，核心 SPH 密度为 0.768 / 0.754 倍参考密度。常规 P90 的成对吸引 −51.01 Pa 与短距排斥 +57.24 Pa 合为 +6.23 Pa。[两档张力的同尺度切片](free_drop_slices.png)
- 8 个新臂均由原生适配器完成 144 个外层区间，合计 54 次拒步、1,206 个接受段。每条接受弦重放通过，粒子质量变化为零，质量分账最大浮点差 $1.36\times10^{-19}$ kg。线性原方程最大相对真残差 $9.999963\times10^{-5}$，低于原阈值 $10^{-4}$。本批为无固体自由滴，阶段 2 的湿接触、力矩、干态与静水压复测取决于是否有过关候选。基准仓原有 48 项 pytest 全部通过。

## 本机复跑

在基准仓根目录使用 Release 版原生 CPU 归档、原始 Phase 2R-1 输入与现有虚拟环境。以下以 S90 为例。回放写入新目录。其他候选依次使用 D90、D94、P90，生成总表时按命令所列顺序传入。每个运行记录原输入指纹、检查点、实验程序 SHA-256、实际配置与命令、原始残差和独立审计。原始轨迹位于本机 runs/surface_followup。

~~~powershell
New-Item -ItemType Directory -Force runs/surface_followup | Out-Null
& ../sphandipc/.tools/w64devkit/bin/g++.exe -std=c++17 -O3 -static-libgcc -static-libstdc++ -shared scripts/archive/surface_followup/cell.cpp -o runs/surface_followup/cell.dll
$env:OPENBLAS_NUM_THREADS='1'
./.venv/Scripts/python.exe scripts/archive/surface_followup/calibrate.py S90
./.venv/Scripts/python.exe scripts/archive/surface_followup/build_cpu.py S90
./.venv/Scripts/python.exe scripts/archive/surface_followup/replay.py S90 g1_cube_to_sphere standard 0 36
./.venv/Scripts/python.exe scripts/archive/surface_followup/replay.py S90 g1_cube_to_sphere high_gamma 0 36
./.venv/Scripts/python.exe scripts/archive/surface_followup/report.py D90 D94 S90 P90
~~~
