# Code_ABC：圆柱尾迹 PIV 后处理，按三人分工（A / B / C）组织 · Cylinder-wake PIV post-processing, organised by team member (A / B / C)

**中文**　本目录用 MATLAB 完成圆柱尾迹 PIV 实验的全部后处理，按三名组员的报告分工拆成三个模块：A 负责实验参数（标定、来流、流量、粒子、采样率），B 负责工作表要求的核心结果（矢量处理、时均场、雷诺应力、TKE），C 负责非定常尾迹和文献对比（POD、相位平均、涡追踪、与 Tremblay 2001 对比）。三个模块共用 `common/` 里的参数和绘图风格，并通过 `.mat` 文件交接数据。

**English**　This folder holds the complete MATLAB post-processing of a PIV experiment on the wake of a circular cylinder, split into three modules that follow the report split among three team members: A covers the experimental parameters (calibration, approach flow, discharge, particles, sampling rate), B the core results the worksheet asks for (vector processing, mean field, Reynolds stresses, TKE), and C the unsteady wake and the literature comparison (POD, phase averaging, vortex tracking, comparison with Tremblay 2001). The modules share the constants and figure style in `common/` and hand data to each other through `.mat` files.

---

## 1. 运行 · How to run

**需要 · Requirements**：MATLAB R2020a or newer (tested on R2025b), Image Processing Toolbox, Statistics and Machine Learning Toolbox, about 4 GB free memory.

**数据 · Data**：课程数据集不包含在仓库中。默认位置是与 `Code_ABC/` 同级的 `data/FM-Lab-WS2627-Group1/`，里面应有 `Data/`、`Samples/`、`Calibration/`；也可以用环境变量 `PIV_DATA` 指定。结果默认写到同级的 `Results_ABC/A`、`/B`、`/C`，可用 `PIV_RESULTS` 改。
The course dataset is not in the repository. By default it is expected in `data/FM-Lab-WS2627-Group1/` next to `Code_ABC/` (with `Data/`, `Samples/`, `Calibration/`), or wherever the environment variable `PIV_DATA` points. Results go to `Results_ABC/A`, `/B`, `/C` next to `Code_ABC/`, or to `PIV_RESULTS`.

```matlab
cd Code_ABC
setenv('PIV_DATA', 'path/to/FM-Lab-WS2627-Group1')   % optional
run_all                                              % whole pipeline, about 2.5 min
run_step('B_processing_mean_turbulence/B3_figures')  % one step; the steps it needs must have run before
```

每个脚本在自己的工作区里运行（`run_step`），所以脚本开头的 `clear` 不影响别的步骤。
Each script runs in its own workspace (`run_step`), so the `clear` at the top of a script does not affect other steps.

## 2. 代码结构 · Code structure

```
Code_ABC/
├── run_all.m                      全流程，按依赖顺序 · whole pipeline in dependency order
├── run_step.m                     单独运行一步 · run one step
├── common/
│   ├── piv_cfg.m                  路径与全部常数 · paths and all constants
│   ├── piv_style.m                配色、色图、默认绘图设置 · colours, colour maps, graphics defaults
│   ├── welch_psd.m                Welch 功率谱 · Welch power spectrum
│   └── zero_cross.m               过零点插值 · interpolated zero crossing
├── A_setup_flow_timing/           成员 A · member A
│   ├── A1_calibration.m
│   ├── A2_inflow_discharge.m
│   ├── A3_dissipation_particles.m
│   ├── A4_sampling_rate.m
│   └── A5_fs_scenarios.m
├── B_processing_mean_turbulence/  成员 B · member B
│   ├── B1_process_vectors.m
│   ├── B2_mean_field.m
│   └── B3_figures.m
└── C_wake_dynamics_literature/    成员 C · member C
    ├── C1_pod_phase.m
    ├── C2_pod_phase_figures.m
    ├── C3_wake_dynamics.m
    ├── C4_literature_figures.m
    └── lit_tremblay.m             目测数字化的文献曲线 · reference curves digitised by eye (±0.02)
```

**常数只在 `common/piv_cfg.m` 里改 · Change constants only in `common/piv_cfg.m`**：圆柱直径 D = 32.15 mm；采用的标定 D = 376.9 px → 0.0853 mm/px；ν、ρ；粒子 50 µm、1016 kg/m³；槽宽 b = 0.060 m（记录表上的 0.60 m 是笔误）；水深 0.118 m；采样频率 f_s = 1 Hz（组内估计，未核实）；frac = 0.4781。
Cylinder diameter D = 32.15 mm; adopted calibration D = 376.9 px → 0.0853 mm/px; ν, ρ; particles 50 µm, 1016 kg/m³; channel width b = 0.060 m (the 0.60 m on the worksheet is a typo); depth 0.118 m; frame rate f_s = 1 Hz (the group's estimate, not verified); frac = 0.4781.

## 3. 各模块的功能与使用 · Modules: what they do and how to use them

坐标原点在圆柱中心，x 顺流、y 向上。按工作表要求，长度用 D、速度用 u_b、雷诺应力和 TKE 用 u_b² 归一化。只有与文献对比的图（L01–L03 和 N03 的 (d) 图）沿用文献的来流速度 U0，因为文献数据就是按 U0 归一化的；这些图的标题里写明了这一点。另有几个例外：F17 是流量推算，保留 m/s；F18 比较几种参考速度下的 St；诊断图 fig_s12 的场平均速度用 m/s；R01 的谱和结构函数按 Kolmogorov 尺度（η、ε）归一化。U0 = 1.183 u_b。
Origin at the cylinder centre, x downstream, y up. As the worksheet asks, lengths are normalised with D, velocities with u_b, and Reynolds stresses and TKE with u_b². Only the literature comparisons (L01–L03 and panel (d) of N03) keep the approach velocity U0, because the reference data are scaled with it; their titles say so. Further exceptions: F17 constructs the discharge and stays in m/s; F18 compares St for several reference velocities; the diagnostic fig_s12 shows the field-mean velocity in m/s; R01 scales its spectra and structure functions with the Kolmogorov scales (η, ε). U0 = 1.183 u_b.

### 成员 A · Member A — `A_setup_flow_timing/`

**报告部分 · Report parts**：PIV 原理、实验装置与两张参数表、测量与标定、第 4 章的采样率与 Strouhal 数。PIV principle, setup and the two parameter tables, measurement and calibration, and the sampling-rate / Strouhal-number part of chapter 4.

| 脚本 · Script | 功能 · What it does | 输出 · Writes |
|---|---|---|
| A1_calibration | 平均粒子图的无粒子圆盘（仅对照）与标定图亮环的圆拟合（三种边缘定义）。Particle-free disc in the mean image (cross-check) and circle fits to the illuminated rim (three edge definitions). | `A_calibration.mat`, fig00, F16 |
| A2_inflow_discharge | 空水槽来流、U0、湍流度；流量 Q（剖面积分、近床幂律、顶部外推、侧壁修正、Monte Carlo、敏感性）；u_b、Re、Fr、阻塞比。Empty-flume inflow, U0, turbulence intensity; discharge Q (profile integral, near-bed power law, top extrapolation, side-wall factor, Monte Carlo, sensitivity); u_b, Re, Fr, blockage. | **`A_inflow.mat`**, F15, F17 |
| A3_dissipation_particles | ε：工作表公式 u_b³/D 与多种数据估计（2/3 律、结构函数、直接梯度、谱拟合）；Kolmogorov 尺度；粒子表（τ_p、沉降速度、Stokes 数）。ε from the worksheet formula and several data-based estimates; Kolmogorov scales; particle table. | `A_kolmogorov.mat`, `A_particles.mat`, R01 |
| A4_sampling_rate | 频谱、相邻样本的相位步长、由涡核运动方向确定混叠符号、f_s = 1 Hz 下的 St。Spectra, phase step between samples, alias sign from the vortex travel, St for f_s = 1 Hz. | `A_timing.mat`, F13, F18 |
| A5_fs_scenarios | f_s = 1 Hz 与 2 Hz 的结果对比；100 样本滑动窗口检验全程采样率是否一致。1 Hz vs 2 Hz; sliding-window test of whether the rate is the same throughout. | `A_fs.mat`, N07, fig_s12 |

**使用 · Use**：两张参数表的数值取自 A2 和 A3 的命令行输出（`nd2`、粒子表）。凡是由帧对之间的时间间隔推算的量（脱涡频率、周期、记录时长、涡的对流速度，以及由脱涡频率算出的 St）都写明 f_s = 1 Hz 是假设；速度只用帧对内的 Δt，不受影响。
The numbers for the two parameter tables come from the console output of A2 and A3 (`nd2`, particle table). Every quantity derived from the time between pairs (shedding frequency, period, record length, vortex convection speed, and the St computed from the shedding frequency) must state that f_s = 1 Hz is an assumption; velocities use only Δt within a pair and are not affected.

### 成员 B · Member B — `B_processing_mean_turbulence/`

**报告部分 · Report parts**：数据处理（预处理、判读、后处理），时均场，雷诺应力（RMS）与湍动能。Data evaluation (preconditioning, interrogation, post-processing), mean field, Reynolds stresses (rms) and turbulent kinetic energy.

| 脚本 · Script | 功能 · What it does | 输出 · Writes |
|---|---|---|
| B1_process_vectors | 位移转速度 u = dispX·M/Δt；在软件处理（Help.txt）之上只做两项：物理范围限制 |位移| > 8 px（= 4.2 u_b）和 Westerweel–Scarano 通用异常检测（3×3、阈值 2、ε = 0.1 px），不替补；有效率 ≥ 50 % 处计算时均、雷诺应力、涡量、平面 TKE。Displacement to velocity; on top of the delivered processing (Help.txt) only a physical range limit |disp| > 8 px (= 4.2 u_b) and the universal outlier detection of Westerweel & Scarano 2005 (3×3, threshold 2, ε = 0.1 px), no replacement; statistics where ≥ 50 % of samples are valid. | **`B_stats.mat`**, **`B_velocity.mat`** |
| B2_mean_field | 中心线速度与 rms、回流区长度 L_r、收敛与 PDF（按 u_b）。Centreline velocity and rms, recirculation length, convergence and PDFs (in units of u_b). | `B_mean.mat` |
| B3_figures | F01 有效率，F02 流线，F03 U/V，F04 涡量，F05 雷诺应力与实测平面 TKE，F07 中心线，F08 剖面，F09 四个原始瞬时场（不插值），F14 收敛与 PDF（peak locking）。Figures F01–F05, F07–F09, F14. | figures |

**使用 · Use**：工作表要求的矢量图、等值线图和线图都在 B3 里。L_r 在报告中从圆柱后缘量起。
All vector, contour and line plots the worksheet asks for are made by B3. L_r is quoted from the rear surface of the cylinder.

### 成员 C · Member C — `C_wake_dynamics_literature/`

**报告部分 · Report parts**：第 4 章非定常尾迹、与文献对比、第 5 章误差汇总与结论。Unsteady wake in chapter 4, literature comparison, error summary and conclusions in chapter 5.

| 脚本 · Script | 功能 · What it does | 输出 · Writes |
|---|---|---|
| C1_pod_phase | 快照 POD（缺失点 regionfill 补齐）；由模态 1、2 定义相位和振幅；振幅 > 0.5 的帧做 12 区间相位平均。Snapshot POD; phase and amplitude from modes 1–2; 12-bin phase average of fields with amplitude > 0.5. | **`C_pod.mat`** |
| C2_pod_phase_figures | F10 模态能量，F11 模态 1–6，F12/F12b 相位平均涡量，V02/V02b 一个完整脱涡周期。POD and shedding-cycle figures. | figures |
| C3_wake_dynamics | 与 Tremblay（2001）对比的中心线和剖面；三重分解（相干/随机）；涡识别、追踪与环量；脱涡间歇性与条件 L_r；上下不对称；谐波；缺失矢量随相位和梯度的变化。Literature comparison, triple decomposition, vortex tracking and circulation, intermittency, asymmetry, harmonics, dropout checks. | **`C_literature.mat`** |
| C4_literature_figures | L01–L03 文献对比，N01 三重分解，N02 涡追踪，N03 间歇性，N05 不对称，N06 谐波。Literature and wake-dynamics figures. | figures, `C_wake_centre.mat`, `C_harmonics.mat` |

**使用 · Use**：文献对比只在展向中线截面成立，并受 Re、阻塞、展长和来流剪切差异的限制。Lourenco & Shih 的数据画在 DNS 的 x/D 站位上，不是等 x′/L_r。
The literature comparison holds for the mid-span plane only and is limited by the differences in Re, blockage, span and inflow shear. Lourenco & Shih data are drawn at the DNS stations x/D, not at equal x′/L_r.

## 4. 数据流 · Data flow

```mermaid
flowchart LR
  D[("course data<br/>课程数据")] --> A1 & B1 & A2
  CFG["common/piv_cfg.m<br/>adopted calibration 采用的标定"] --> B1
  A1["A1 calibration<br/>标定"] -. checks 核对 .-> CFG
  B1["B1 vectors and statistics<br/>矢量与统计"] -->|B_stats, B_velocity| A2 & B2 & C1
  A2["A2 inflow, Q, u_b<br/>来流与流量"] -->|"A_inflow: U0, u_b, bprof"| B2 & C2 & C3 & C4 & A3 & A4 & A5 & B3
  B2["B2 mean field<br/>时均场"] -->|B_mean| B3
  C1["C1 POD and phase<br/>POD 与相位"] -->|"C_pod: phi, amp, a, phase averages"| C2 & C3 & A3 & A4 & A5 & C4
  C3["C3 wake dynamics<br/>尾迹动力学"] -->|"C_literature: vortex tracks, wavelengths"| A4 & A5 & C4
```

| 交接文件 · Hand-off file | 产生 · From | 使用 · Used by | 关键内容 · Key content |
|---|---|---|---|
| `B/B_stats.mat`, `B/B_velocity.mat` | B1 | 所有后续步骤 · all later steps | 网格、时均、应力、有效率；全部 4069 个速度场 · grid, means, stresses, valid fraction; all 4069 velocity fields |
| `A/A_inflow.mat` | A2 | B2, B3, C2–C4, A3–A5 | U0、u_b、Q、Re、来流剖面 · U0, u_b, Q, Re, approach-flow profile |
| `B/B_mean.mat` | B2 | B3 | L_r、中心线、收敛数据 · L_r, centreline, convergence data |
| `C/C_pod.mat` | C1 | C2–C4, A3–A5 | POD 系数、相位 φ、振幅、相位平均场 · POD coefficients, phase, amplitude, phase averages |
| `C/C_literature.mat` | C3 | A4, A5, C4 | 涡轨迹、波长、三重分解 · vortex tracks, wavelengths, triple decomposition |

运行顺序 · Run order：A1 → B1 → A2 → B2 → C1 → C2 → C3 → A3 → A4 → A5 → B3 → C4

归档 · Archive：因汇报时间限制移出报告的脚本放在 `archive/`，不在 `run_all` 中运行，见 [`archive/README.md`](archive/README.md)。Scripts moved out of the report because of the time limit are in `archive/`; `run_all` does not run them (see [`archive/README.md`](archive/README.md)).

## 5. 关键结论 · Key results

| 量 · Quantity | 值 · Value | 来源 · Script |
|---|---|---|
| 放大率 · Magnification | 0.0853 mm/px（亮环 ring peak；无粒子圆盘法高 7.2 % · particle-free disc 7.2 % higher） | A1 |
| 有效矢量 · Valid vectors | 70.0 % | B1 |
| 来流湍流度 · Inflow turbulence | Tu 11.7 %, Tv 9.2 % | A2 |
| 流量 · Discharge Q | 0.384 l/s（95 %：0.364–0.402） | A2 |
| 断面平均流速 · Bulk velocity u_b | 0.0542 m/s；U0（圆柱高度 · at cylinder height）0.0641 m/s | A2 |
| 雷诺数 · Reynolds number | Re_D = u_b D/ν ≈ 1900（阻塞修正 · blockage-corrected ≈ 2600）；阻塞比 · blockage D/y0 = 0.27 | A2 |
| 回流区长度 · Recirculation length | L_r = 1.39 D（从后缘 · from the rear surface）；文献实验 · reference experiments 1.4 ± 0.1 D | B2 |
| POD 模态 1 + 2 能量 · Energy of POD modes 1 + 2 | 39.7 %（22.7 % + 17.0 %） | C1 |
| 中心线上的相干占比 · Coherent share on the axis | 平面 TKE · in-plane TKE 42 / 54 / 54 %；其中 · of which u′u′ 14 / 18 / 15 %，v′v′ 55 / 67 / 68 %（x/D = 1.5 / 2 / 2.5，振幅 > 0.5 的帧 · fields with amplitude > 0.5） | C3 |
| 条件 L_r · Conditional L_r | 1.62 / 1.41 / 1.20 D（弱/中/强脱落 · weak/medium/strong shedding） | C3 |
| 相位步长 · Phase step per sample | 圆均值 · circular mean −172.1°，f/f_s = n + 0.478；数据不是时间解析的 · not time-resolved | A4 |
| Strouhal 数 · Strouhal number | 0.206（f_s = 1 Hz、n = 0，阻塞修正速度 · blockage-corrected velocity）；St 0.18–0.24 对应 · corresponds to f_s = 0.87–1.16 Hz | A4, A5 |
| 采样率一致性 · Rate consistency | 有效单步中 79.3 % 像 1 Hz，3.6 % 像 2 Hz · of the valid single steps, 79.3 % look like 1 Hz and 3.6 % like 2 Hz | A5 |
| 耗散率 · Dissipation | 工作表 · worksheet u_b³/D = 4.95e-3 m²/s³；数据估计 · data 1.4e-4 – 8.5e-4 m²/s³ | A3 |
| 粒子 · Particles | τ_p = 0.15 ms，沉降 · settling 0.028 mm/s；Stokes 0.011（工作表 ε）/ 0.002–0.005（数据 ε） | A3 |

**结论 · Conclusions**

- 粒子能跟随流动：两种 ε 下 Stokes 数都远小于 0.1，沉降速度约为 u_b 的 5 × 10⁻⁴。 The particles follow the flow: the Stokes number is far below 0.1 for either ε, and the settling velocity is about 5 × 10⁻⁴ u_b.
- 时均回流区长度与文献实验一致，只能说明量级合理，因为 Re、阻塞和展长都不同。 The mean recirculation length agrees with the reference experiments, which shows only that the magnitude is plausible, since Re, blockage and span differ.
- 尾迹由卡门涡街主导。在中心线 x/D = 2–2.5 处，振幅 > 0.5 的帧中约一半的平面 TKE 来自相干脱涡，主要在横向分量 v′v′（约 2/3），流向 u′u′ 只有约 15 %。所以 B 的 v′v′ 图主要反映涡街，不能当作随机湍流解释。 The wake is dominated by the Kármán vortex street. At x/D = 2–2.5 on the axis, about half of the in-plane TKE of the fields with amplitude > 0.5 is coherent shedding, mostly in the transverse component v′v′ (about 2/3), while only about 15 % of u′u′ is coherent. B's v′v′ map therefore shows mainly the vortex street, not random turbulence.
- 数据不是时间解析的。速度只由帧对内的间隔 Δt = 3000 µs 决定，与帧对之间的采样率 f_s 无关。f_s = 1 Hz 时 St = 0.206；2 Hz 会给出 St ≈ 0.41，远超出圆柱尾迹的常见范围 0.18–0.24。这个判断依据的是文献中的 St，不是数据本身的证明；由帧对间隔推算的量（脱涡频率、周期、对流速度和 St）都依赖 f_s 的假设。 The data are not time-resolved. Velocities depend only on the pulse separation within a pair, Δt = 3000 µs, not on the rate f_s at which pairs are recorded. f_s = 1 Hz gives St = 0.206; 2 Hz would give St ≈ 0.41, far outside the usual range 0.18–0.24 for a cylinder wake. This judgement rests on the Strouhal numbers in the literature, not on proof from the data; every quantity derived from the time between pairs (shedding frequency, period, convection speed and St) depends on the assumed f_s.

## 6. 已知限制 · Known limitations

- **参考速度 · Reference velocity**：u_b 来自 A2 的流量反推（95 % 区间约 ±5 %），它的不确定度会传到所有以 u_b 或其幂归一化的量（长度 x/D 不受影响）。文献对比图用 U0，其中按速度归一化的数值不能与其他图直接比较（U0 = 1.183 u_b）。 u_b comes from the discharge estimate in A2 (95 % range about ±5 %), and its uncertainty carries over to every quantity normalised with u_b or its powers (lengths x/D are not affected). The literature figures use U0, so their velocity-normalised values are not directly comparable with the other figures (U0 = 1.183 u_b).
- **采样率 · Frame rate**：f_s（帧对之间的采样率）未核实；导师说过记录可能分几段、中间有中断。中断会影响跨段的相位步长、频谱和自相关，不影响时均、rms 等系综统计。帧对内的 Δt = 3000 µs 是确定的。 f_s (the rate between pairs) is unverified; the record may consist of several runs with breaks. Breaks affect the phase steps across them, the spectra and the autocorrelations, not ensemble statistics such as means and rms. The pulse separation Δt = 3000 µs within a pair is known.
- **Peak locking**：位移 PDF 在整像素处有尖峰，rms 有偏差，均值基本不受影响。 Displacement PDFs peak at integer pixels; rms values are biased, means hardly.
- **缺失矢量 · Dropout**：有效率随相位变化：上剪切层测点（x/D ≈ 1.0–1.5）0.52–0.66，下剪切层测点 0.58–0.72，中心线 x/D ≈ 2 处 0.62–0.73。相位平均和 rms 可能偏低。 The valid fraction varies with phase: 0.52–0.66 at the upper shear-layer points (x/D ≈ 1.0–1.5), 0.58–0.72 at the lower one, 0.62–0.73 on the axis at x/D ≈ 2. Phase averages and rms may be biased low.
- **相位方向 · Phase direction**：F12 和 A5 固定按 φ 递减为时间正向（由 A4 的涡运动方向确定）；V02 自动判断。重算 POD 后应确认方向仍一致。 F12 and A5 take decreasing φ as time (fixed from A4); V02 detects it. Re-check after recomputing the POD.
- **其他 · Other**：archive/B/B4 第二种 L_r 估计用固定门槛 x/D = 1.27；A2 的 Monte Carlo 列抽样是简化处理，不是完整 bootstrap；A3 的直接梯度 ε 公式在各向同性下给 14ν⟨u_x²⟩（标准值 15）；文献曲线目测数字化，约 ±0.02。 archive/B/B4's second L_r estimator uses a fixed gate x/D = 1.27; A2's column resampling is a simplification, not a full bootstrap; A3's direct-gradient ε formula gives 14ν⟨u_x²⟩ under isotropy (15 is standard); reference curves are digitised by eye (about ±0.02).

## 7. 版本说明 · Change log

- 由原流程 `src/` 的 s1–s12 及两份审稿复核脚本按分工重排。重排后（未做下面的修正前）全部数组与原结果逐元素相同。 Reorganised from the original scripts s1–s12 and two review scripts. Right after the reorganisation, before the fixes below, every array matched the original results exactly.
- 重排时的改动 · Changes made while reorganising：F02/F07 的 L_r 标签改为从后缘量（1.39 D，原为从中心的 1.89 D）；R01 的工作表 ε 改用 u_b³/D = 4.95e-3（原为旧槽宽的 6.68e-3）；u_b 和 frac 改为读取，不再写死；U_c/U0 = 0.36（原 0.38 是按 0.5 Hz 算的旧值）。 L_r labels in F02/F07 now from the rear surface; worksheet ε in R01 now 4.95e-3; u_b and frac read instead of typed; U_c/U0 = 0.36 (the old 0.38 used 0.5 Hz).
- 两轮外部代码审核后的修正 · Fixes after two rounds of external code review：A5 的步长比例只统计有效步长（79.3 % / 3.6 %，原为 60.3 % / 2.7 %）；A4 统一取 f = 0.478 Hz（周期 2.09 s、1945 个周期、F18 标线），F18 的坐标随 f_s 缩放；F02 标题的 Re 改用 u_b（1900，原为按 U0 的 2248）；F05 改画实测平面 TKE；L02/L03 标明 L&S 不是等 x′/L_r；B4 标明固定门槛；注释更正。 A5 step fractions over valid steps only; A4 uses f = 0.478 Hz throughout and F18 scales with f_s; F02 Re based on u_b; F05 shows the measured in-plane TKE; L02/L03 state that L&S is not at equal x′/L_r; B4 labels the fixed gate; comment fixes.
- 按工作表改归一化 · Normalisation as the worksheet asks：以下自有结果图（F02–F09、F12/F12b、F13、F14、F15、V01、V02、N01、N02、N05、N06、N07、R01）改为速度 / u_b、应力和 TKE / u_b²、生成项 / (u_b³/D)，色标范围近似按相同比例调整，部分区域仍会饱和（与改动前类似）；文献对比图保持 U0，F17（流量推算）保留 m/s，F18 本身比较多种参考速度下的 St。由此变化的数值：涡核对流速度 U_c/u_b = 0.43（U_c/U0 = 0.36），来流剪切参数 β = 0.280（按 U0 为 0.237）。 The figures of our own results listed above now use velocities / u_b, stresses and TKE / u_b², production / (u_b³/D), with colour limits scaled approximately by the same factors (some regions still saturate, as before); literature figures keep U0, F17 (discharge construction) stays in m/s, and F18 compares St for several reference velocities by design. Numbers that change: vortex convection speed U_c/u_b = 0.43 (U_c/U0 = 0.36), approach-flow shear β = 0.280 (0.237 with U0).
