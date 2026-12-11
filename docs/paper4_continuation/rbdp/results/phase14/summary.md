# Phase 14: P5r at Stage 4 (B = 6), threshold-search check, belief-grid convergence

## WP1. RB-DP against P5r on held-out windows, belief grid G = 201

P5r_lex (primary): mixing / continuous deflation of the lowest-adaptive-risk policy among the cost-optimal IID policies. P5r_8, 16, 32, inf: Farey order 8, 16, 32 and continuous deflation of the IID policy the sparse solver happens to execute.

### T = 64, B = 6, alpha = 0.05: 100 datasets, 4577 windows

RB-DP window costs identical to Stage 4 (G = 201) on 100/100 datasets. Unrepaired P5 breaks the adaptive budget on 11 (max 20.00 alpha).

| policy | mean cost | RB-DP - policy, window-pooled [95% CI] | equal-weighted datasets [95% CI] | RB-DP lower / tie / higher | fitted cost: mean (max) RB-DP - policy | max risk/alpha | promoted | labels |
|---|---|---|---|---|---|---|---|---|
| P7 | 27.5701 | +0.0000 [+0.0000, +0.0000] | +0.0000 [+0.0000, +0.0000] | 0/100/0 | +0.00e+00 (+0.0e+00) | 1.0000 | 0.278 | 2.366 |
| P5r_lex | 27.6092 | -0.0391 [-0.0733, -0.0094] | -0.0575 [-0.1139, -0.0111] | 9/89/2 | -2.02e-02 (+7.1e-15) | 1.0000 | 0.269 | 2.296 |
| P5r_8 | 27.6043 | -0.0342 [-0.0642, -0.0087] | -0.0490 [-0.0920, -0.0134] | 9/89/2 | -2.12e-02 (+7.1e-15) | 1.0000 | 0.268 | 2.290 |
| P5r_16 | 27.6049 | -0.0348 [-0.0637, -0.0107] | -0.0482 [-0.0897, -0.0141] | 9/89/2 | -2.08e-02 (+7.1e-15) | 1.0000 | 0.270 | 2.303 |
| P5r_32 | 27.6042 | -0.0341 [-0.0624, -0.0107] | -0.0467 [-0.0876, -0.0137] | 9/89/2 | -2.06e-02 (+7.1e-15) | 1.0000 | 0.270 | 2.304 |
| P5r_inf | 27.6042 | -0.0341 [-0.0624, -0.0107] | -0.0467 [-0.0876, -0.0137] | 9/89/2 | -2.06e-02 (+7.1e-15) | 1.0000 | 0.270 | 2.304 |
| P5 | 27.5946 | -0.0245 [-0.0528, -0.0029] | -0.0373 [-0.0800, -0.0076] | 8/89/3 | +1.63e-03 (+5.5e-02) | 20.0000 | 0.277 | 2.389 |
| never | 35.8643 | -8.2942 [-13.4247, -4.4929] | -7.8917 [-10.2204, -5.8946] | 77/10/13 | -5.96e+00 (+3.6e-15) | 0.0000 | 0.000 | 0.000 |

P5r repairs: P5r_lex: {'none needed': 89, 'mixing': 7, 'deflated': 4}, alpha' differs from order 8 on 6, fitted cost below order 8 on 3 (max gain 5.9e-02; deflated branch alone 5.9e-02); P5r_8: {'none needed': 89, 'mixing': 8, 'deflated': 3}, alpha' differs from order 8 on 0, fitted cost below order 8 on 0 (max gain 0.0e+00; deflated branch alone 0.0e+00); P5r_16: {'none needed': 89, 'mixing': 6, 'deflated': 5}, alpha' differs from order 8 on 5, fitted cost below order 8 on 2 (max gain 2.2e-02; deflated branch alone 2.2e-02); P5r_32: {'none needed': 89, 'mixing': 6, 'deflated': 5}, alpha' differs from order 8 on 6, fitted cost below order 8 on 3 (max gain 3.1e-02; deflated branch alone 3.1e-02); P5r_inf: {'none needed': 89, 'mixing': 6, 'deflated': 5}, alpha' differs from order 8 on 6, fitted cost below order 8 on 3 (max gain 3.4e-02; deflated branch alone 3.4e-02)

### T = 64, B = 6, alpha = 0.1: 100 datasets, 4577 windows

RB-DP window costs identical to Stage 4 (G = 201) on 100/100 datasets. Unrepaired P5 breaks the adaptive budget on 15 (max 10.00 alpha).

| policy | mean cost | RB-DP - policy, window-pooled [95% CI] | equal-weighted datasets [95% CI] | RB-DP lower / tie / higher | fitted cost: mean (max) RB-DP - policy | max risk/alpha | promoted | labels |
|---|---|---|---|---|---|---|---|---|
| P7 | 26.8129 | +0.0000 [+0.0000, +0.0000] | +0.0000 [+0.0000, +0.0000] | 0/100/0 | +0.00e+00 (+0.0e+00) | 1.0000 | 0.327 | 2.635 |
| P5r_lex | 26.8474 | -0.0345 [-0.0843, +0.0082] | -0.0594 [-0.1573, +0.0128] | 8/85/7 | -4.43e-02 (+7.1e-15) | 1.0000 | 0.315 | 2.550 |
| P5r_8 | 26.8363 | -0.0234 [-0.0669, +0.0199] | -0.0560 [-0.1524, +0.0125] | 11/85/4 | -5.20e-02 (+7.1e-15) | 1.0000 | 0.314 | 2.546 |
| P5r_16 | 26.8427 | -0.0298 [-0.0698, +0.0058] | -0.0618 [-0.1564, +0.0044] | 9/86/5 | -4.69e-02 (+7.1e-15) | 1.0000 | 0.316 | 2.557 |
| P5r_32 | 26.8423 | -0.0294 [-0.0694, +0.0068] | -0.0610 [-0.1564, +0.0056] | 10/85/5 | -4.50e-02 (+7.1e-15) | 1.0000 | 0.316 | 2.558 |
| P5r_inf | 26.8423 | -0.0294 [-0.0694, +0.0068] | -0.0610 [-0.1564, +0.0056] | 10/85/5 | -4.49e-02 (+7.1e-15) | 1.0000 | 0.316 | 2.558 |
| P5 | 26.8291 | -0.0162 [-0.0506, +0.0088] | +0.0026 [-0.0237, +0.0294] | 7/85/8 | +3.71e-03 (+1.3e-01) | 10.0000 | 0.326 | 2.661 |
| never | 35.8643 | -9.0514 [-14.2524, -5.0750] | -9.0708 [-11.6499, -6.9116] | 78/10/12 | -7.18e+00 (+1.1e-14) | 0.0000 | 0.000 | 0.000 |

P5r repairs: P5r_lex: {'none needed': 85, 'mixing': 5, 'deflated': 10}, alpha' differs from order 8 on 10, fitted cost below order 8 on 7 (max gain 3.4e-01; deflated branch alone 3.4e-01); P5r_8: {'none needed': 85, 'mixing': 8, 'deflated': 7}, alpha' differs from order 8 on 0, fitted cost below order 8 on 0 (max gain 0.0e+00; deflated branch alone 0.0e+00); P5r_16: {'none needed': 85, 'mixing': 5, 'deflated': 10}, alpha' differs from order 8 on 8, fitted cost below order 8 on 5 (max gain 2.6e-01; deflated branch alone 2.6e-01); P5r_32: {'none needed': 85, 'mixing': 5, 'deflated': 10}, alpha' differs from order 8 on 9, fitted cost below order 8 on 6 (max gain 3.4e-01; deflated branch alone 3.4e-01); P5r_inf: {'none needed': 85, 'mixing': 5, 'deflated': 10}, alpha' differs from order 8 on 10, fitted cost below order 8 on 7 (max gain 3.4e-01; deflated branch alone 3.4e-01)

### T = 128, B = 6, alpha = 0.05: 98 datasets, 2090 windows

RB-DP window costs identical to Stage 4 (G = 201) on 98/98 datasets. Unrepaired P5 breaks the adaptive budget on 23 (max 20.00 alpha).

| policy | mean cost | RB-DP - policy, window-pooled [95% CI] | equal-weighted datasets [95% CI] | RB-DP lower / tie / higher | fitted cost: mean (max) RB-DP - policy | max risk/alpha | promoted | labels |
|---|---|---|---|---|---|---|---|---|
| P7 | 54.3737 | +0.0000 [+0.0000, +0.0000] | +0.0000 [+0.0000, +0.0000] | 0/98/0 | +0.00e+00 (+0.0e+00) | 1.0000 | 0.281 | 2.346 |
| P5r_lex | 54.6914 | -0.3177 [-0.8103, -0.0150] | -0.2809 [-0.7894, +0.0888] | 14/75/9 | -1.65e-01 (+1.4e-14) | 1.0000 | 0.258 | 2.204 |
| P5r_8 | 54.7581 | -0.3844 [-1.0113, -0.0039] | -0.3632 [-0.9368, +0.0383] | 13/76/9 | -1.97e-01 (+1.4e-14) | 1.0000 | 0.259 | 2.217 |
| P5r_16 | 54.6874 | -0.3138 [-0.8121, -0.0090] | -0.3191 [-0.8352, +0.0404] | 15/76/7 | -1.70e-01 (+1.4e-14) | 1.0000 | 0.261 | 2.238 |
| P5r_32 | 54.6549 | -0.2812 [-0.7238, -0.0090] | -0.2975 [-0.7916, +0.0422] | 15/76/7 | -1.67e-01 (+1.4e-14) | 1.0000 | 0.262 | 2.241 |
| P5r_inf | 54.6358 | -0.2621 [-0.6727, -0.0089] | -0.2812 [-0.7722, +0.0480] | 15/76/7 | -1.67e-01 (+1.4e-14) | 1.0000 | 0.262 | 2.243 |
| P5 | 54.5515 | -0.1778 [-0.4382, +0.0002] | -0.2089 [-0.6184, +0.0748] | 13/78/7 | +8.00e-03 (+1.5e-01) | 20.0000 | 0.275 | 2.377 |
| never | 71.3407 | -16.9670 [-28.3426, -8.9938] | -16.0331 [-20.8403, -11.8147] | 70/10/18 | -1.22e+01 (+0.0e+00) | 0.0000 | 0.000 | 0.000 |

P5r repairs: P5r_lex: {'none needed': 75, 'deflated': 20, 'mixing': 3}, alpha' differs from order 8 on 16, fitted cost below order 8 on 13 (max gain 9.3e-01; deflated branch alone 9.3e-01); P5r_8: {'none needed': 75, 'mixing': 6, 'deflated': 17}, alpha' differs from order 8 on 0, fitted cost below order 8 on 0 (max gain 0.0e+00; deflated branch alone 0.0e+00); P5r_16: {'none needed': 75, 'mixing': 4, 'deflated': 19}, alpha' differs from order 8 on 15, fitted cost below order 8 on 12 (max gain 7.6e-01; deflated branch alone 7.6e-01); P5r_32: {'none needed': 75, 'mixing': 4, 'deflated': 19}, alpha' differs from order 8 on 16, fitted cost below order 8 on 13 (max gain 8.7e-01; deflated branch alone 8.7e-01); P5r_inf: {'none needed': 75, 'mixing': 4, 'deflated': 19}, alpha' differs from order 8 on 16, fitted cost below order 8 on 13 (max gain 8.8e-01; deflated branch alone 8.8e-01)

### T = 128, B = 6, alpha = 0.1: 98 datasets, 2090 windows

RB-DP window costs identical to Stage 4 (G = 201) on 98/98 datasets. Unrepaired P5 breaks the adaptive budget on 24 (max 10.00 alpha).

| policy | mean cost | RB-DP - policy, window-pooled [95% CI] | equal-weighted datasets [95% CI] | RB-DP lower / tie / higher | fitted cost: mean (max) RB-DP - policy | max risk/alpha | promoted | labels |
|---|---|---|---|---|---|---|---|---|
| P7 | 53.0802 | +0.0000 [+0.0000, +0.0000] | +0.0000 [+0.0000, +0.0000] | 0/98/0 | +0.00e+00 (+0.0e+00) | 1.0000 | 0.332 | 2.665 |
| P5r_lex | 53.5419 | -0.4617 [-1.0123, -0.0733] | -0.6693 [-1.3016, -0.1249] | 16/75/7 | -3.74e-01 (+7.1e-15) | 1.0000 | 0.304 | 2.518 |
| P5r_8 | 53.5196 | -0.4393 [-0.9010, -0.1165] | -0.6654 [-1.2478, -0.1685] | 19/74/5 | -3.95e-01 (+7.1e-15) | 1.0000 | 0.304 | 2.530 |
| P5r_16 | 53.5263 | -0.4461 [-0.9056, -0.1233] | -0.6681 [-1.2507, -0.1713] | 18/74/6 | -3.81e-01 (+7.1e-15) | 1.0000 | 0.305 | 2.539 |
| P5r_32 | 53.5134 | -0.4332 [-0.8962, -0.1144] | -0.6439 [-1.2198, -0.1477] | 18/74/6 | -3.79e-01 (+7.1e-15) | 1.0000 | 0.306 | 2.541 |
| P5r_inf | 53.5077 | -0.4275 [-0.8811, -0.1133] | -0.6390 [-1.2124, -0.1457] | 18/74/6 | -3.77e-01 (+7.1e-15) | 1.0000 | 0.306 | 2.544 |
| P5 | 53.0575 | +0.0228 [-0.1597, +0.2064] | +0.0623 [-0.3321, +0.4251] | 11/75/12 | +1.09e-02 (+1.7e-01) | 10.0000 | 0.331 | 2.734 |
| never | 71.3407 | -18.2604 [-29.6020, -9.9101] | -18.3699 [-23.8618, -13.5159] | 71/10/17 | -1.47e+01 (+1.4e-14) | 0.0000 | 0.000 | 0.000 |

P5r repairs: P5r_lex: {'none needed': 74, 'deflated': 18, 'mixing': 6}, alpha' differs from order 8 on 17, fitted cost below order 8 on 14 (max gain 9.3e-01; deflated branch alone 9.3e-01); P5r_8: {'none needed': 74, 'deflated': 18, 'mixing': 6}, alpha' differs from order 8 on 0, fitted cost below order 8 on 0 (max gain 0.0e+00; deflated branch alone 0.0e+00); P5r_16: {'none needed': 74, 'deflated': 21, 'mixing': 3}, alpha' differs from order 8 on 11, fitted cost below order 8 on 8 (max gain 7.4e-01; deflated branch alone 7.4e-01); P5r_32: {'none needed': 74, 'deflated': 21, 'mixing': 3}, alpha' differs from order 8 on 12, fitted cost below order 8 on 9 (max gain 8.9e-01; deflated branch alone 8.9e-01); P5r_inf: {'none needed': 74, 'deflated': 21, 'mixing': 3}, alpha' differs from order 8 on 17, fitted cost below order 8 on 14 (max gain 9.0e-01; deflated branch alone 9.0e-01)

## WP1. RB-DP against P5r on held-out windows, belief grid G = 401

P5r_lex (primary): mixing / continuous deflation of the lowest-adaptive-risk policy among the cost-optimal IID policies. P5r_8, 16, 32, inf: Farey order 8, 16, 32 and continuous deflation of the IID policy the sparse solver happens to execute.

### T = 64, B = 6, alpha = 0.05: 100 datasets, 4577 windows

RB-DP window costs identical to Stage 4 (G = 201) on 92/100 datasets. Unrepaired P5 breaks the adaptive budget on 11 (max 20.00 alpha).

| policy | mean cost | RB-DP - policy, window-pooled [95% CI] | equal-weighted datasets [95% CI] | RB-DP lower / tie / higher | fitted cost: mean (max) RB-DP - policy | max risk/alpha | promoted | labels |
|---|---|---|---|---|---|---|---|---|
| P7 | 27.5703 | +0.0000 [+0.0000, +0.0000] | +0.0000 [+0.0000, +0.0000] | 0/100/0 | +0.00e+00 (+0.0e+00) | 1.0000 | 0.279 | 2.368 |
| P5r_lex | 27.6076 | -0.0373 [-0.0713, -0.0079] | -0.0415 [-0.0948, +0.0015] | 8/89/3 | -2.02e-02 (+7.1e-15) | 1.0000 | 0.269 | 2.296 |
| P5r_8 | 27.6002 | -0.0299 [-0.0601, -0.0050] | -0.0286 [-0.0717, +0.0017] | 8/89/3 | -2.12e-02 (+7.1e-15) | 1.0000 | 0.269 | 2.297 |
| P5r_16 | 27.6008 | -0.0304 [-0.0596, -0.0069] | -0.0277 [-0.0670, +0.0001] | 8/89/3 | -2.08e-02 (+7.1e-15) | 1.0000 | 0.271 | 2.309 |
| P5r_32 | 27.6012 | -0.0309 [-0.0601, -0.0074] | -0.0285 [-0.0678, -0.0007] | 8/89/3 | -2.06e-02 (+7.1e-15) | 1.0000 | 0.271 | 2.310 |
| P5r_inf | 27.6012 | -0.0309 [-0.0601, -0.0074] | -0.0285 [-0.0678, -0.0007] | 8/89/3 | -2.06e-02 (+7.1e-15) | 1.0000 | 0.271 | 2.310 |
| P5 | 27.5937 | -0.0234 [-0.0516, -0.0018] | -0.0210 [-0.0413, -0.0042] | 7/89/4 | +1.63e-03 (+5.5e-02) | 20.0000 | 0.278 | 2.390 |
| never | 35.8643 | -8.2940 [-13.4233, -4.4942] | -7.8937 [-10.2149, -5.8690] | 76/10/14 | -5.96e+00 (+3.6e-15) | 0.0000 | 0.000 | 0.000 |

P5r repairs: P5r_lex: {'none needed': 89, 'mixing': 7, 'deflated': 4}, alpha' differs from order 8 on 6, fitted cost below order 8 on 3 (max gain 5.9e-02; deflated branch alone 5.9e-02); P5r_8: {'none needed': 89, 'mixing': 7, 'deflated': 4}, alpha' differs from order 8 on 0, fitted cost below order 8 on 0 (max gain 0.0e+00; deflated branch alone 0.0e+00); P5r_16: {'none needed': 89, 'mixing': 5, 'deflated': 6}, alpha' differs from order 8 on 5, fitted cost below order 8 on 2 (max gain 2.2e-02; deflated branch alone 2.2e-02); P5r_32: {'none needed': 89, 'mixing': 5, 'deflated': 6}, alpha' differs from order 8 on 6, fitted cost below order 8 on 3 (max gain 3.1e-02; deflated branch alone 3.1e-02); P5r_inf: {'none needed': 89, 'mixing': 5, 'deflated': 6}, alpha' differs from order 8 on 6, fitted cost below order 8 on 3 (max gain 3.4e-02; deflated branch alone 3.4e-02)

### T = 64, B = 6, alpha = 0.1: 100 datasets, 4577 windows

RB-DP window costs identical to Stage 4 (G = 201) on 83/100 datasets. Unrepaired P5 breaks the adaptive budget on 15 (max 10.00 alpha).

| policy | mean cost | RB-DP - policy, window-pooled [95% CI] | equal-weighted datasets [95% CI] | RB-DP lower / tie / higher | fitted cost: mean (max) RB-DP - policy | max risk/alpha | promoted | labels |
|---|---|---|---|---|---|---|---|---|
| P7 | 26.8186 | +0.0000 [+0.0000, +0.0000] | +0.0000 [+0.0000, +0.0000] | 0/100/0 | +0.00e+00 (+0.0e+00) | 1.0000 | 0.327 | 2.637 |
| P5r_lex | 26.8553 | -0.0367 [-0.0885, +0.0076] | -0.0636 [-0.1650, +0.0126] | 8/85/7 | -4.43e-02 (+7.1e-15) | 1.0000 | 0.315 | 2.552 |
| P5r_8 | 26.8467 | -0.0281 [-0.0779, +0.0190] | -0.0637 [-0.1684, +0.0136] | 10/85/5 | -5.20e-02 (+7.1e-15) | 1.0000 | 0.314 | 2.545 |
| P5r_16 | 26.8517 | -0.0331 [-0.0773, +0.0038] | -0.0668 [-0.1649, +0.0039] | 9/86/5 | -4.69e-02 (+7.1e-15) | 1.0000 | 0.316 | 2.557 |
| P5r_32 | 26.8512 | -0.0326 [-0.0769, +0.0049] | -0.0660 [-0.1640, +0.0047] | 10/85/5 | -4.50e-02 (+7.1e-15) | 1.0000 | 0.316 | 2.558 |
| P5r_inf | 26.8512 | -0.0326 [-0.0769, +0.0049] | -0.0660 [-0.1640, +0.0047] | 10/85/5 | -4.49e-02 (+7.1e-15) | 1.0000 | 0.316 | 2.558 |
| P5 | 26.8376 | -0.0190 [-0.0540, +0.0071] | -0.0014 [-0.0306, +0.0275] | 7/85/8 | +3.71e-03 (+1.3e-01) | 10.0000 | 0.326 | 2.660 |
| never | 35.8643 | -9.0457 [-14.2509, -5.0745] | -9.0699 [-11.6328, -6.9115] | 78/10/12 | -7.18e+00 (+1.1e-14) | 0.0000 | 0.000 | 0.000 |

P5r repairs: P5r_lex: {'none needed': 85, 'mixing': 5, 'deflated': 10}, alpha' differs from order 8 on 10, fitted cost below order 8 on 7 (max gain 3.4e-01; deflated branch alone 3.4e-01); P5r_8: {'none needed': 85, 'mixing': 8, 'deflated': 7}, alpha' differs from order 8 on 0, fitted cost below order 8 on 0 (max gain 0.0e+00; deflated branch alone 0.0e+00); P5r_16: {'none needed': 85, 'mixing': 5, 'deflated': 10}, alpha' differs from order 8 on 8, fitted cost below order 8 on 5 (max gain 2.6e-01; deflated branch alone 2.6e-01); P5r_32: {'none needed': 85, 'mixing': 5, 'deflated': 10}, alpha' differs from order 8 on 9, fitted cost below order 8 on 6 (max gain 3.4e-01; deflated branch alone 3.4e-01); P5r_inf: {'none needed': 85, 'mixing': 5, 'deflated': 10}, alpha' differs from order 8 on 10, fitted cost below order 8 on 7 (max gain 3.4e-01; deflated branch alone 3.4e-01)

### T = 128, B = 6, alpha = 0.05: 98 datasets, 2090 windows

RB-DP window costs identical to Stage 4 (G = 201) on 75/98 datasets. Unrepaired P5 breaks the adaptive budget on 23 (max 20.00 alpha).

| policy | mean cost | RB-DP - policy, window-pooled [95% CI] | equal-weighted datasets [95% CI] | RB-DP lower / tie / higher | fitted cost: mean (max) RB-DP - policy | max risk/alpha | promoted | labels |
|---|---|---|---|---|---|---|---|---|
| P7 | 54.3488 | +0.0000 [+0.0000, +0.0000] | +0.0000 [+0.0000, +0.0000] | 0/98/0 | +0.00e+00 (+0.0e+00) | 1.0000 | 0.283 | 2.347 |
| P5r_lex | 54.6636 | -0.3148 [-0.8094, -0.0091] | -0.2764 [-0.7830, +0.1013] | 12/75/11 | -1.65e-01 (+1.4e-14) | 1.0000 | 0.259 | 2.202 |
| P5r_8 | 54.7265 | -0.3777 [-1.0015, +0.0050] | -0.3540 [-0.9275, +0.0522] | 13/76/9 | -1.97e-01 (+1.4e-14) | 1.0000 | 0.262 | 2.223 |
| P5r_16 | 54.6521 | -0.3033 [-0.8001, +0.0020] | -0.3012 [-0.8208, +0.0583] | 14/76/8 | -1.70e-01 (+1.4e-14) | 1.0000 | 0.265 | 2.246 |
| P5r_32 | 54.6196 | -0.2708 [-0.7109, +0.0020] | -0.2795 [-0.7732, +0.0590] | 14/76/8 | -1.67e-01 (+1.4e-14) | 1.0000 | 0.265 | 2.249 |
| P5r_inf | 54.6005 | -0.2517 [-0.6646, +0.0034] | -0.2632 [-0.7587, +0.0712] | 14/76/8 | -1.67e-01 (+1.4e-14) | 1.0000 | 0.266 | 2.252 |
| P5 | 54.5200 | -0.1712 [-0.4251, +0.0089] | -0.2018 [-0.6148, +0.0852] | 12/77/9 | +8.00e-03 (+1.5e-01) | 20.0000 | 0.278 | 2.385 |
| never | 71.3407 | -16.9918 [-28.3657, -8.9918] | -16.1625 [-20.9705, -11.9875] | 70/10/18 | -1.22e+01 (+0.0e+00) | 0.0000 | 0.000 | 0.000 |

P5r repairs: P5r_lex: {'none needed': 75, 'deflated': 20, 'mixing': 3}, alpha' differs from order 8 on 16, fitted cost below order 8 on 13 (max gain 9.3e-01; deflated branch alone 9.3e-01); P5r_8: {'none needed': 75, 'mixing': 6, 'deflated': 17}, alpha' differs from order 8 on 0, fitted cost below order 8 on 0 (max gain 0.0e+00; deflated branch alone 0.0e+00); P5r_16: {'none needed': 75, 'mixing': 4, 'deflated': 19}, alpha' differs from order 8 on 15, fitted cost below order 8 on 12 (max gain 7.6e-01; deflated branch alone 7.6e-01); P5r_32: {'none needed': 75, 'mixing': 4, 'deflated': 19}, alpha' differs from order 8 on 16, fitted cost below order 8 on 13 (max gain 8.7e-01; deflated branch alone 8.7e-01); P5r_inf: {'none needed': 75, 'mixing': 4, 'deflated': 19}, alpha' differs from order 8 on 16, fitted cost below order 8 on 13 (max gain 8.8e-01; deflated branch alone 8.8e-01)

### T = 128, B = 6, alpha = 0.1: 98 datasets, 2090 windows

RB-DP window costs identical to Stage 4 (G = 201) on 73/98 datasets. Unrepaired P5 breaks the adaptive budget on 24 (max 10.00 alpha).

| policy | mean cost | RB-DP - policy, window-pooled [95% CI] | equal-weighted datasets [95% CI] | RB-DP lower / tie / higher | fitted cost: mean (max) RB-DP - policy | max risk/alpha | promoted | labels |
|---|---|---|---|---|---|---|---|---|
| P7 | 53.0918 | +0.0000 [+0.0000, +0.0000] | +0.0000 [+0.0000, +0.0000] | 0/98/0 | +0.00e+00 (+0.0e+00) | 1.0000 | 0.332 | 2.668 |
| P5r_lex | 53.5501 | -0.4583 [-1.0183, -0.0692] | -0.6530 [-1.2883, -0.0993] | 14/75/9 | -3.74e-01 (+7.1e-15) | 1.0000 | 0.305 | 2.522 |
| P5r_8 | 53.5168 | -0.4251 [-0.8952, -0.0967] | -0.6324 [-1.2146, -0.1369] | 18/74/6 | -3.95e-01 (+7.1e-15) | 1.0000 | 0.307 | 2.544 |
| P5r_16 | 53.5236 | -0.4319 [-0.9040, -0.1060] | -0.6350 [-1.2235, -0.1396] | 17/74/7 | -3.81e-01 (+7.1e-15) | 1.0000 | 0.309 | 2.554 |
| P5r_32 | 53.5107 | -0.4190 [-0.8944, -0.0937] | -0.6108 [-1.1995, -0.1171] | 17/74/7 | -3.79e-01 (+7.1e-15) | 1.0000 | 0.309 | 2.556 |
| P5r_inf | 53.5050 | -0.4133 [-0.8758, -0.0935] | -0.6060 [-1.1901, -0.1171] | 17/74/7 | -3.77e-01 (+7.1e-15) | 1.0000 | 0.310 | 2.558 |
| P5 | 53.0619 | +0.0299 [-0.1524, +0.2087] | +0.0668 [-0.3213, +0.4307] | 10/75/13 | +1.09e-02 (+1.7e-01) | 10.0000 | 0.333 | 2.741 |
| never | 71.3407 | -18.2489 [-29.5724, -9.9026] | -18.4557 [-23.8933, -13.6483] | 71/10/17 | -1.47e+01 (+1.4e-14) | 0.0000 | 0.000 | 0.000 |

P5r repairs: P5r_lex: {'none needed': 74, 'deflated': 18, 'mixing': 6}, alpha' differs from order 8 on 17, fitted cost below order 8 on 14 (max gain 9.3e-01; deflated branch alone 9.3e-01); P5r_8: {'none needed': 74, 'deflated': 18, 'mixing': 6}, alpha' differs from order 8 on 0, fitted cost below order 8 on 0 (max gain 0.0e+00; deflated branch alone 0.0e+00); P5r_16: {'none needed': 74, 'deflated': 21, 'mixing': 3}, alpha' differs from order 8 on 11, fitted cost below order 8 on 8 (max gain 7.4e-01; deflated branch alone 7.4e-01); P5r_32: {'none needed': 74, 'deflated': 21, 'mixing': 3}, alpha' differs from order 8 on 12, fitted cost below order 8 on 9 (max gain 8.9e-01; deflated branch alone 8.9e-01); P5r_inf: {'none needed': 74, 'deflated': 21, 'mixing': 3}, alpha' differs from order 8 on 17, fitted cost below order 8 on 14 (max gain 9.0e-01; deflated branch alone 9.0e-01)

## WP2. Threshold search of the cost-optimal comparators (fitted-model cost, exact risk)

gain = coarse-to-fine cost - stronger search cost; VOI share = gain / (C0 - coarse-to-fine cost).

| T, B, alpha | method | cells | levels | c2f evaluations (mean) | cells where exhaustive is better (>1e-9) | max gain | max gain / VOI | max gain with HZ extra levels | max gain with two-level randomisation |
|---|---|---|---|---|---|---|---|---|---|
| 32, 4, 0.1 | CR-E | 24 | 20-20 | 11.7 | 1 | 5.91e-04 | 2.06e-01 | - | 1.03e+00 |
| 32, 4, 0.1 | CR-EB | 24 | 22-22 | 11.6 | 0 | 0.00e+00 | 0.00e+00 | - | 1.03e+00 |
| 32, 4, 0.1 | CR-EB2 | 24 | 22-22 | 11.6 | 0 | 0.00e+00 | 0.00e+00 | - | 1.03e+00 |
| 32, 4, 0.1 | HZ | 24 | 14-40 | 12.5 | 1 | 4.18e-01 | 2.80e-01 | 4.18e-01 | 1.03e+00 |
| 32, 4, 0.1 | SMT | 24 | 10-10 | 9.0 | 0 | 0.00e+00 | 0.00e+00 | - | 1.06e+00 |
| 32, 4, 0.1 | WSR-PE | 24 | 15-15 | 10.8 | 0 | 0.00e+00 | 0.00e+00 | - | 1.03e+00 |
| 32, 4, 0.1 | WSR-aG | 24 | 14-14 | 10.0 | 0 | 0.00e+00 | 0.00e+00 | - | 1.03e+00 |
| 64, 6, 0.05 | CR-E | 12 | 73-73 | 14.9 | 0 | 0.00e+00 | 0.00e+00 | - | 1.48e+00 |
| 64, 6, 0.05 | CR-EB | 12 | 77-77 | 15.5 | 3 | 1.73e+00 | 1.15e-01 | - | 3.27e+00 |
| 64, 6, 0.05 | CR-EB2 | 12 | 77-77 | 15.5 | 2 | 1.73e+00 | 1.15e-01 | - | 3.27e+00 |
| 64, 6, 0.05 | HZ | 12 | 50-180 | 16.8 | 1 | 1.60e-01 | 2.72e-02 | 1.60e-01 | 2.05e+00 |
| 64, 6, 0.05 | SMT | 12 | 24-24 | 12.6 | 0 | 0.00e+00 | 0.00e+00 | - | 1.73e-01 |
| 64, 6, 0.05 | WSR-PE | 12 | 28-28 | 12.2 | 0 | 0.00e+00 | 0.00e+00 | - | 1.82e+00 |
| 64, 6, 0.05 | WSR-aG | 12 | 53-53 | 14.5 | 0 | 0.00e+00 | 0.00e+00 | - | 2.05e+00 |
| 64, 6, 0.1 | CR-E | 12 | 73-73 | 14.8 | 10 | 2.41e+01 | 1.23e+00 | - | 2.56e+01 |
| 64, 6, 0.1 | CR-EB | 12 | 77-77 | 16.0 | 0 | 0.00e+00 | 0.00e+00 | - | 2.10e+00 |
| 64, 6, 0.1 | CR-EB2 | 12 | 77-77 | 16.2 | 1 | 2.89e-04 | 7.81e-02 | - | 2.10e+00 |
| 64, 6, 0.1 | HZ | 12 | 50-180 | 16.8 | 0 | 0.00e+00 | 0.00e+00 | 2.34e-01 | 1.56e+00 |
| 64, 6, 0.1 | SMT | 12 | 24-24 | 12.8 | 0 | 0.00e+00 | 0.00e+00 | - | 1.83e-01 |
| 64, 6, 0.1 | WSR-PE | 12 | 28-28 | 12.7 | 0 | 0.00e+00 | 0.00e+00 | - | 4.21e+00 |
| 64, 6, 0.1 | WSR-aG | 12 | 53-53 | 14.1 | 1 | 2.84e-02 | 6.14e-02 | - | 2.60e-01 |
| 128, 6, 0.05 | CR-E | 12 | 73-73 | 14.8 | 0 | 0.00e+00 | 0.00e+00 | - | 2.60e+00 |
| 128, 6, 0.05 | CR-EB | 12 | 77-77 | 15.0 | 2 | 3.95e-01 | 3.34e-02 | - | 3.77e+00 |
| 128, 6, 0.05 | CR-EB2 | 12 | 77-77 | 15.0 | 2 | 3.95e-01 | 3.34e-02 | - | 3.77e+00 |
| 128, 6, 0.05 | HZ | 4 | 61-180 | 16.2 | 1 | 7.91e-03 | 2.99e-02 | 7.91e-03 | 4.55e+00 |
| 128, 6, 0.05 | SMT | 12 | 24-24 | 12.6 | 0 | 0.00e+00 | 0.00e+00 | - | 3.06e-01 |
| 128, 6, 0.05 | WSR-PE | 12 | 28-28 | 12.2 | 0 | 0.00e+00 | 0.00e+00 | - | 3.77e+00 |
| 128, 6, 0.05 | WSR-aG | 12 | 53-53 | 14.6 | 0 | 0.00e+00 | 0.00e+00 | - | 4.55e+00 |
| 128, 6, 0.1 | CR-E | 12 | 73-73 | 14.8 | 10 | 5.04e+01 | 1.27e+00 | - | 5.31e+01 |
| 128, 6, 0.1 | CR-EB | 12 | 77-77 | 15.8 | 1 | 1.11e-05 | 2.71e-03 | - | 5.19e+00 |
| 128, 6, 0.1 | CR-EB2 | 12 | 77-77 | 15.9 | 1 | 1.11e-05 | 2.71e-03 | - | 5.19e+00 |
| 128, 6, 0.1 | HZ | 4 | 61-180 | 17.0 | 0 | 0.00e+00 | 0.00e+00 | 0.00e+00 | 1.57e+00 |
| 128, 6, 0.1 | SMT | 12 | 24-24 | 12.8 | 0 | 0.00e+00 | 0.00e+00 | - | 3.21e-01 |
| 128, 6, 0.1 | WSR-PE | 12 | 28-28 | 12.6 | 0 | 0.00e+00 | 0.00e+00 | - | 9.50e+00 |
| 128, 6, 0.1 | WSR-aG | 12 | 53-53 | 14.1 | 1 | 2.84e-02 | 6.14e-02 | - | 4.54e-01 |

HZ candidate coverage (20,000 random schedules per cell): share of reachable levels that are not candidates 0.091-0.826; share inside the candidate range 0.921-1.000; largest distance to a candidate 5.870

## WP3. Belief-grid convergence of RB-DP

U = exact cost of the extracted policy, L = lattice-exact DP value (lower bound). rel = (U - L) / (C0 - U).

| T, B, alpha | G | cells | max U - L | median U - L | max rel | max U_201 - U_G | max |risk - alpha| excess | promoted | windows executed differently from G = 201 | held-out mean cost | median s (max) | max MB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 64, 6, 0.05 | 201 | 8 | 1.11e-03 | 1.39e-05 | 9.60e-03 | +0.00e+00 (min +0.0e+00) | 0.0e+00 | 0.4159 | 0/327 | 28.2583 | 3.4 (4.6) | 148 |
| 64, 6, 0.05 | 401 | 8 | 4.58e-04 | 6.32e-08 | 5.04e-03 | +1.27e-06 (min +0.0e+00) | 0.0e+00 | 0.4159 | 1/327 | 28.2613 | 4.7 (6.0) | 181 |
| 64, 6, 0.05 | 801 | 8 | 2.48e-04 | 1.72e-09 | 2.05e-03 | +1.55e-06 (min +0.0e+00) | 0.0e+00 | 0.4159 | 2/327 | 28.2705 | 7.3 (8.8) | 219 |
| 64, 6, 0.1 | 201 | 8 | 1.85e-03 | 1.17e-04 | 9.60e-03 | +0.00e+00 (min +0.0e+00) | 0.0e+00 | 0.4862 | 0/327 | 25.6100 | 3.4 (3.9) | 148 |
| 64, 6, 0.1 | 401 | 8 | 5.98e-04 | 5.61e-05 | 5.04e-03 | +2.53e-06 (min +0.0e+00) | 0.0e+00 | 0.4862 | 2/327 | 25.6162 | 4.7 (5.4) | 176 |
| 64, 6, 0.1 | 801 | 8 | 1.35e-04 | 4.25e-05 | 2.05e-03 | +3.09e-06 (min +0.0e+00) | 0.0e+00 | 0.4862 | 7/327 | 25.6284 | 7.3 (8.2) | 231 |
| 128, 6, 0.05 | 201 | 16 | 2.00e-03 | 8.04e-05 | 1.36e-02 | +0.00e+00 (min +0.0e+00) | 0.0e+00 | 0.3374 | 0/326 | 55.9100 | 7.5 (8.3) | 200 |
| 128, 6, 0.05 | 401 | 16 | 1.59e-03 | 5.35e-06 | 8.28e-03 | +1.11e-06 (min -2.8e-14) | 0.0e+00 | 0.3374 | 9/326 | 55.9223 | 10.4 (11.4) | 245 |
| 128, 6, 0.05 | 801 | 16 | 5.85e-04 | 1.86e-09 | 3.56e-03 | +4.64e-04 (min -5.7e-14) | 0.0e+00 | 0.3405 | 13/326 | 55.9345 | 16.1 (18.1) | 321 |
| 128, 6, 0.1 | 201 | 16 | 4.70e-03 | 7.74e-05 | 1.71e-02 | +0.00e+00 (min +0.0e+00) | 0.0e+00 | 0.4110 | 0/326 | 53.3900 | 7.4 (8.5) | 205 |
| 128, 6, 0.1 | 401 | 16 | 4.42e-03 | 3.60e-05 | 1.61e-02 | +2.90e-05 (min -5.7e-14) | 0.0e+00 | 0.4080 | 15/326 | 53.5862 | 10.2 (11.5) | 235 |
| 128, 6, 0.1 | 801 | 16 | 1.76e-03 | 5.24e-06 | 6.38e-03 | +1.17e-03 (min -8.5e-14) | 0.0e+00 | 0.4110 | 25/326 | 53.6044 | 16.2 (18.3) | 319 |

## WP3 on all cells: G = 401 minus G = 201 (held-out cost; clustered bootstrap), positive = dearer at G = 401

| T, B, alpha | datasets | RB-DP [95% CI] | P5r_lex [95% CI] | RB-DP windows changed | largest dataset share of the RB-DP shift | fitted U_201 - U_401 max | U - L max at G = 201, 401 |
|---|---|---|---|---|---|---|---|
| 64, 6, 0.05 | 100 | +0.0002 [-0.0044, +0.0055] | -0.0015 [-0.0054, +0.0011] | 33/4577 | screen100/seoul_bike +0.0017 | 1.73e-05 | 1.11e-03, 5.54e-04 |
| 64, 6, 0.1 | 100 | +0.0057 [-0.0075, +0.0229] | +0.0079 [-0.0046, +0.0247] | 56/4577 | screen100/elec_MT_010 +0.0063 | 1.73e-04 | 2.24e-03, 1.05e-03 |
| 128, 6, 0.05 | 98 | -0.0249 [-0.0557, +0.0008] | -0.0278 [-0.0555, -0.0067] | 59/2090 | screen100/elec_MT_041 -0.0072 | 2.59e-06 | 2.63e-03, 1.59e-03 |
| 128, 6, 0.1 | 98 | +0.0115 [-0.0419, +0.0847] | +0.0082 [-0.0382, +0.0808] | 80/2090 | screen100/elec_MT_011 +0.0282 | 8.30e-05 | 4.70e-03, 4.42e-03 |

