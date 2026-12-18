# Cylinder-wake PIV analysis · 圆柱尾迹 PIV 数据分析 · PIV-Auswertung des Zylindernachlaufs

MATLAB post-processing of a planar PIV measurement of the wake behind a circular cylinder in an open water channel (TUM Fluid Mechanics Lab, WS 2026/27, Group 1). The code is organised by the three parts of the group report:

| Part · 分工 | Folder · 目录 | Topics · 内容 |
|---|---|---|
| A | [`Code_ABC/A_setup_flow_timing/`](Code_ABC/A_setup_flow_timing/) | calibration, approach flow, discharge, particles, sampling rate · 标定、来流、流量、粒子、采样率 |
| B | [`Code_ABC/B_processing_mean_turbulence/`](Code_ABC/B_processing_mean_turbulence/) | vector processing, mean field, Reynolds stresses, TKE · 矢量处理、时均场、雷诺应力、湍动能 |
| C | [`Code_ABC/C_wake_dynamics_literature/`](Code_ABC/C_wake_dynamics_literature/) | POD, phase averaging, vortex tracking, literature comparison · POD、相位平均、涡追踪、文献对比 |

<p align="center">
  <img src="docs/img/F12b_phase_animation.gif" width="49%" alt="phase-averaged vorticity">
  <img src="docs/img/N01_triple_decomposition.png" width="49%" alt="triple decomposition">
</p>

## Quick start · 快速开始 · Schnellstart

1. Put the course dataset in `data/FM-Lab-WS2627-Group1/` (layout in [`data/README.md`](data/README.md)), or point `PIV_DATA` to it. The data are not in this repository.
   课程数据不在仓库里：放到 `data/FM-Lab-WS2627-Group1/`，或用 `PIV_DATA` 指定位置。
   Die Kursdaten sind nicht im Repository: nach `data/FM-Lab-WS2627-Group1/` legen oder `PIV_DATA` setzen.
2. Run in MATLAB · 在 MATLAB 中运行 · In MATLAB ausführen:

```matlab
cd Code_ABC
setenv('PIV_DATA', 'path/to/FM-Lab-WS2627-Group1')   % optional
run_all                                              % whole pipeline, about 2.5 min
run_step('B_processing_mean_turbulence/B3_figures')  % one step
```

Results are written to `Results_ABC/A`, `/B`, `/C` (not tracked by git).
结果写到 `Results_ABC/A`、`/B`、`/C`（不纳入版本控制）。

**Full documentation · 完整说明 · Vollständige Dokumentation:** [`Code_ABC/README.md`](Code_ABC/README.md) (run order, data flow, hand-off files, key results) · web version on [GitHub Pages](https://adkl1117.github.io/PIV/).

All constants (cylinder diameter, magnification, fluid properties, channel size, assumed frame rate) live in one file: [`Code_ABC/common/piv_cfg.m`](Code_ABC/common/piv_cfg.m).
所有常数只在 `Code_ABC/common/piv_cfg.m` 中修改。

## Earlier version · 旧版本 · Frühere Version

The original single pipeline (`src/s1 … s10`) is kept under the tag [`v0-original`](https://github.com/adkl1117/PIV/tree/v0-original).
原来的 `src/` 流程保存在标签 `v0-original` 中。
Die ursprüngliche Auswertung (`src/`) ist unter dem Tag `v0-original` erhalten.

## References · 参考文献 · Literatur

- F. Tremblay (2001). *Direct and large-eddy simulation of flow around a circular cylinder at subcritical Reynolds numbers.* Doctoral thesis, Technische Universität München.
- J. Westerweel, F. Scarano (2005). Universal outlier detection for PIV data. *Experiments in Fluids* 39, 1096–1100.
- B. J. Cantwell, D. Coles (1983). An experimental study of entrainment and transport in the turbulent near wake of a circular cylinder. *Journal of Fluid Mechanics* 136, 321–374.
