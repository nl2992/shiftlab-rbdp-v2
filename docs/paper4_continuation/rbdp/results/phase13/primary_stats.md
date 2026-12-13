# Stage 4 primary comparison and Holm-corrected family

Primary: T, B, alpha = (128, 6, 0.1); dataset-clustered paired bootstrap, 10000 draws. Negative favours RB-DP.

| comparator | datasets | windows | RB-DP - comparator [95% CI] | relative [95% CI] | p |
|---|---|---|---|---|---|
| HZ | 98 | 2090 | -1.281 [-2.296, -0.424] | -2.36% [-4.23, -0.80] | 0.0018 |
| CR | 98 | 2090 | -2.241 [-3.412, -1.277] | -4.05% [-6.24, -2.31] | 0.0001 |
| WSR | 98 | 2090 | -0.368 [-0.983, +0.147] | -0.69% [-1.84, +0.29] | 0.1708 |
| SMT | 98 | 2090 | -0.678 [-1.361, -0.092] | -1.26% [-2.54, -0.18] | 0.0186 |
| ALL | 98 | 2090 | -0.587 [-1.191, -0.066] | -1.09% [-2.20, -0.13] | 0.0256 |

Family: RB-DP minus best fit-selected comparator, 7 configurations, Holm over the family.

| (T, B, alpha) | datasets | RB-DP - best [95% CI] | relative | p | Holm p |
|---|---|---|---|---|---|
| (128, 6, 0.05) | 98 | -0.391 [-0.737, -0.065] | -0.71% | 0.0204 | 0.1428 |
| (128, 6, 0.1) | 98 | -0.587 [-1.194, -0.087] | -1.09% | 0.0208 | 0.1428 |
| (128, 8, 0.1) | 31 | -0.110 [-0.553, +0.240] | -0.19% | 0.5824 | 1.0000 |
| (64, 6, 0.05) | 100 | -0.073 [-0.185, +0.026] | -0.27% | 0.1558 | 0.6232 |
| (64, 6, 0.1) | 100 | -0.096 [-0.274, +0.071] | -0.36% | 0.2600 | 0.7800 |
| (64, 8, 0.05) | 74 | -0.034 [-0.173, +0.105] | -0.12% | 0.6290 | 1.0000 |
| (64, 8, 0.1) | 97 | -0.129 [-0.291, +0.018] | -0.48% | 0.0882 | 0.4410 |

Pooled over the 7 configurations (100 datasets, clustered by dataset): relative difference -0.48% [-0.87, -0.15], p = 0.0034; point estimate favours RB-DP in 7 of 7 configurations.

Savings over never promoting at (128, 6, 0.1): RB-DP 18.260; extra savings relative to each comparator: HZ +7.5%, CR +14.0%, WSR +2.1%, SMT +3.9%, ALL +3.3%
Held-out price of safety (RB-DP - unrepaired i.i.d.-optimal P5, 98 datasets): 0.0228 per window; gain over best comparator 0.5871; ratio 25.8x
