# Stage 4: held-out replay at larger horizons and budgets

## T = 64, B = 6, alpha = 0.05

datasets replayed: 100 (of 100 attempted); windows: 4577; RB-DP mean realised cost 27.5701; max exact RB-DP risk / alpha 1.0000

| method | mean cost | RB-DP - method [95% CI] | RB-DP lower / tie / higher | max risk/alpha |
|---|---|---|---|---|
| HZ | 27.9245 | -0.3544 [-0.6593, -0.1176] | 44/23/33 | 1.0000 |
| CR | 28.1611 | -0.5910 [-0.9081, -0.3180] | 56/14/30 | 1.0000 |
| WSR | 28.1623 | -0.5922 [-0.9094, -0.3408] | 61/11/28 | 1.0000 |
| SMT | 27.6477 | -0.0776 [-0.1930, +0.0181] | 43/22/35 | 1.0000 |
| ALL | 27.6434 | -0.0733 [-0.1891, +0.0245] | 36/34/30 | 1.0000 |

mean time per dataset: RB-DP solve 3.4s; calibrating and replaying the 42 comparator variants 151.8s; peak RSS 6125 MB

## T = 64, B = 6, alpha = 0.1

datasets replayed: 100 (of 100 attempted); windows: 4577; RB-DP mean realised cost 26.8129; max exact RB-DP risk / alpha 1.0000

| method | mean cost | RB-DP - method [95% CI] | RB-DP lower / tie / higher | max risk/alpha |
|---|---|---|---|---|
| HZ | 27.1940 | -0.3811 [-0.7334, -0.0851] | 52/20/28 | 1.0000 |
| CR | 27.4527 | -0.6398 [-1.0360, -0.3255] | 57/13/30 | 1.0000 |
| WSR | 26.8683 | -0.0554 [-0.2470, +0.1203] | 46/12/42 | 1.0000 |
| SMT | 26.9619 | -0.1490 [-0.3967, +0.0614] | 50/12/38 | 1.0000 |
| ALL | 26.9088 | -0.0959 [-0.2681, +0.0725] | 45/22/33 | 1.0000 |

mean time per dataset: RB-DP solve 6.3s; calibrating and replaying the 42 comparator variants 340.4s; peak RSS 3363 MB

## T = 64, B = 8, alpha = 0.05

datasets replayed: 74 (of 74 attempted); windows: 3921; RB-DP mean realised cost 27.3503; max exact RB-DP risk / alpha 1.0000

| method | mean cost | RB-DP - method [95% CI] | RB-DP lower / tie / higher | max risk/alpha |
|---|---|---|---|---|
| HZ | 27.8203 | -0.4700 [-0.8644, -0.1746] | 32/18/24 | 1.0000 |
| WSR | 27.3539 | -0.0036 [-0.1411, +0.1409] | 34/13/27 | 1.0000 |
| SMT | 27.8564 | -0.5061 [-0.9253, -0.1909] | 37/11/26 | 1.0000 |
| ALL | 27.3841 | -0.0338 [-0.1694, +0.1078] | 31/22/21 | 1.0000 |

mean time per dataset: RB-DP solve 6.8s; calibrating and replaying the 42 comparator variants 488.9s; peak RSS 8929 MB

## T = 64, B = 8, alpha = 0.1

datasets replayed: 97 (of 97 attempted); windows: 4444; RB-DP mean realised cost 26.4916; max exact RB-DP risk / alpha 1.0000

| method | mean cost | RB-DP - method [95% CI] | RB-DP lower / tie / higher | max risk/alpha |
|---|---|---|---|---|
| HZ | 26.7987 | -0.3071 [-0.5515, -0.0959] | 44/19/34 | 1.0000 |
| CR | 26.7995 | -0.3079 [-0.4758, -0.1714] | 53/10/34 | 1.0000 |
| WSR | 26.7249 | -0.2333 [-0.3808, -0.1039] | 51/11/35 | 1.0000 |
| SMT | 27.2023 | -0.7107 [-1.0836, -0.4096] | 60/11/26 | 1.0000 |
| ALL | 26.6203 | -0.1287 [-0.2965, +0.0232] | 41/21/35 | 1.0000 |

mean time per dataset: RB-DP solve 8.1s; calibrating and replaying the 42 comparator variants 570.2s; peak RSS 9145 MB

## T = 128, B = 6, alpha = 0.05

datasets replayed: 98 (of 100 attempted); windows: 2090; RB-DP mean realised cost 54.3737; max exact RB-DP risk / alpha 1.0000

| method | mean cost | RB-DP - method [95% CI] | RB-DP lower / tie / higher | max risk/alpha |
|---|---|---|---|---|
| HZ | 55.5782 | -1.2045 [-2.0084, -0.4320] | 44/24/30 | 1.0000 |
| CR | 56.0896 | -1.7159 [-2.6892, -0.9530] | 56/13/29 | 1.0000 |
| WSR | 56.0423 | -1.6686 [-2.6284, -0.8529] | 56/11/31 | 1.0000 |
| SMT | 54.6807 | -0.3070 [-0.6521, +0.0047] | 33/31/34 | 1.0000 |
| ALL | 54.7646 | -0.3909 [-0.7292, -0.0773] | 30/41/27 | 1.0000 |

mean time per dataset: RB-DP solve 7.8s; calibrating and replaying the 42 comparator variants 365.1s; peak RSS 7267 MB

## T = 128, B = 6, alpha = 0.1

datasets replayed: 98 (of 100 attempted); windows: 2090; RB-DP mean realised cost 53.0802; max exact RB-DP risk / alpha 1.0000

| method | mean cost | RB-DP - method [95% CI] | RB-DP lower / tie / higher | max risk/alpha |
|---|---|---|---|---|
| HZ | 54.3616 | -1.2814 [-2.2834, -0.4437] | 41/19/38 | 1.0000 |
| CR | 55.3214 | -2.2412 [-3.4592, -1.2747] | 57/15/26 | 1.0000 |
| WSR | 53.4483 | -0.3680 [-0.9558, +0.1465] | 38/13/47 | 1.0000 |
| SMT | 53.7586 | -0.6784 [-1.3740, -0.0899] | 45/10/43 | 1.0000 |
| ALL | 53.6674 | -0.5871 [-1.1953, -0.0977] | 35/22/41 | 1.0000 |

mean time per dataset: RB-DP solve 9.4s; calibrating and replaying the 42 comparator variants 419.1s; peak RSS 6590 MB

## T = 128, B = 8, alpha = 0.05

datasets replayed: 32 (of 33 attempted); windows: 1101; RB-DP mean realised cost 59.7125; max exact RB-DP risk / alpha 1.0000

| method | mean cost | RB-DP - method [95% CI] | RB-DP lower / tie / higher | max risk/alpha |
|---|---|---|---|---|
| HZ | 61.0240 | -1.3116 [-2.5846, -0.4253] | 10/14/8 | 1.0000 |
| SMT | 60.6499 | -0.9375 [-1.9604, -0.1430] | 11/7/14 | 1.0000 |

mean time per dataset: RB-DP solve 8.8s; calibrating and replaying the 42 comparator variants 940.1s; peak RSS 8816 MB

## T = 128, B = 8, alpha = 0.1

datasets replayed: 31 (of 32 attempted); windows: 1033; RB-DP mean realised cost 58.6064; max exact RB-DP risk / alpha 1.0000

| method | mean cost | RB-DP - method [95% CI] | RB-DP lower / tie / higher | max risk/alpha |
|---|---|---|---|---|
| HZ | 59.0521 | -0.4457 [-0.9320, -0.0779] | 9/15/7 | 1.0000 |
| CR | 58.6193 | -0.0129 [-0.4734, +0.3790] | 12/7/12 | 1.0000 |
| WSR | 58.7441 | -0.1378 [-0.8393, +0.3747] | 11/8/12 | 1.0000 |
| SMT | 59.6375 | -1.0311 [-2.3101, -0.1001] | 13/8/10 | 1.0000 |
| ALL | 58.7160 | -0.1096 [-0.5530, +0.2227] | 6/16/9 | 1.0000 |

mean time per dataset: RB-DP solve 11.1s; calibrating and replaying the 42 comparator variants 1152.0s; peak RSS 8593 MB

