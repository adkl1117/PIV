# Archive · 归档

Scripts and figures moved out of the report and the presentation because the talk is limited to 5 minutes per person. Nothing here is deleted: every script still runs by hand after `run_all`, for example

```matlab
cd Code_ABC
run_step('archive/B/B4_lr_convergence')
```

`run_all` does not run anything in this folder, and no script outside it depends on it.

因汇报每人只有 5 分钟，以下脚本和图移出报告与汇报，但没有删除：`run_all` 之后仍可单独运行（见上例）。`run_all` 不运行本目录，其他脚本也不依赖它。

## B · Member B

| File · 文件 | Moved from · 原位置 | Contents · 内容 | Output · 输出 |
|---|---|---|---|
| `B/B3x_extra_figures.m` | `B3_figures.m` (sections F06, V01) and the skewness / production lines of `B1_process_vectors.m` | F06 in-plane TKE production and skewness of u′, v′; V01 valid-fraction threshold 0.5 vs 0.4 · 生成项与偏度；有效率阈值 0.5 与 0.4 对比 | `B/F06_production_skewness.png`, `B/V01_mean_vf04_vs_vf05.png` |
| `B/B4_lr_convergence.m` | `B_processing_mean_turbulence/` | Convergence of L_r with averaging length, L_r on displaced centrelines · L_r 的统计收敛 | `B/B_convergence.mat`, `B/N04_Lr_convergence.png` |

Also removed from `B2_mean_field.m` (not in the worksheet or the task split): wake deficit and half-width at six stations, and the reversal angle of the tangential velocity on a ring at r = 0.66 D. That angle is not the separation angle (separation is measured on the cylinder surface), so it is not kept. The earlier version is in the git history.

另外从 `B2_mean_field.m` 删去了（工作表和分工都没有要求）：六个站位的尾迹亏损与半宽，以及 r = 0.66 D 圆周上切向速度反向角——它不是分离角，因此不保留。旧版本在 git 历史中。

## A, C

Members A and C can add `A/` and `C/` here in the same way. · A、C 可以用同样方式加入 `A/`、`C/`。
