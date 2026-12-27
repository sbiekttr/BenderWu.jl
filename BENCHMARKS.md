# BenderWu — Julia vs Mathematica benchmarks

Exact-rational timings of this package against the reference Mathematica
implementation `BenderWu.m` ([arXiv:1608.08256](https://arxiv.org/abs/1608.08256)),
computing ε_l for l = 0…N at fixed level ν. See
[benchmark/README.md](benchmark/README.md) for methodology and reproduction.

## Setup

| | |
|---|---|
| Julia      | 1.13.5 |
| Mathematica| 15.0.0 for Mac OS X ARM (64-bit) (May 19, 2026) |
| CPU        | Apple M1 Pro (10 threads) |
| OS         | Darwin / aarch64 |

## Validation

**60/60** cases match exactly.

## Potentials

| name | V(x) |
|---|---|
| quartic | x²/2 + x⁴ |
| mixed_parity | x²/2 + x³ + x⁴ |
| sextic | x²/2 + x⁶ |
| octic | x²/2 + x⁸ |

## Results

### Per-potential timings

![quartic](benchmark/plots/quartic.png)

![mixed_parity](benchmark/plots/mixed_parity.png)

![sextic](benchmark/plots/sextic.png)

![octic](benchmark/plots/octic.png)

### Speedup at ν = 0 (Mathematica / Julia median time)

![Speedup](benchmark/plots/speedup.png)

### Timing table

| potential | ν | N | Julia | Mathematica | speedup |
|---|---|---|---:|---:|---:|
| quartic | 0 | 10 | 0.014 ms | 4.90 ms | 350× |
| quartic | 0 | 20 | 0.029 ms | 16.34 ms | 570× |
| quartic | 0 | 30 | 0.052 ms | 33.88 ms | 648× |
| quartic | 0 | 40 | 0.083 ms | 64.66 ms | 778× |
| quartic | 0 | 50 | 0.126 ms | 109.6 ms | 867× |
| quartic | 1 | 10 | 0.014 ms | 5.14 ms | 363× |
| quartic | 1 | 20 | 0.031 ms | 16.85 ms | 552× |
| quartic | 1 | 30 | 0.056 ms | 34.78 ms | 619× |
| quartic | 1 | 40 | 0.084 ms | 62.25 ms | 742× |
| quartic | 1 | 50 | 0.131 ms | 105.3 ms | 804× |
| quartic | 5 | 10 | 0.017 ms | 6.01 ms | 360× |
| quartic | 5 | 20 | 0.031 ms | 21.47 ms | 687× |
| quartic | 5 | 30 | 0.056 ms | 43.76 ms | 787× |
| quartic | 5 | 40 | 0.089 ms | 75.40 ms | 846× |
| quartic | 5 | 50 | 0.134 ms | 126.8 ms | 943× |
| mixed_parity | 0 | 10 | 0.018 ms | 7.31 ms | 396× |
| mixed_parity | 0 | 20 | 0.049 ms | 27.25 ms | 557× |
| mixed_parity | 0 | 30 | 0.081 ms | 68.39 ms | 850× |
| mixed_parity | 0 | 40 | 0.136 ms | 130.1 ms | 955× |
| mixed_parity | 0 | 50 | 0.223 ms | 218.5 ms | 982× |
| mixed_parity | 1 | 10 | 0.018 ms | 7.52 ms | 409× |
| mixed_parity | 1 | 20 | 0.043 ms | 29.02 ms | 681× |
| mixed_parity | 1 | 30 | 0.088 ms | 69.58 ms | 789× |
| mixed_parity | 1 | 40 | 0.140 ms | 130.8 ms | 934× |
| mixed_parity | 1 | 50 | 0.225 ms | 222.3 ms | 989× |
| mixed_parity | 5 | 10 | 0.019 ms | 8.73 ms | 459× |
| mixed_parity | 5 | 20 | 0.051 ms | 34.15 ms | 663× |
| mixed_parity | 5 | 30 | 0.084 ms | 86.75 ms | 1033× |
| mixed_parity | 5 | 40 | 0.147 ms | 159.4 ms | 1083× |
| mixed_parity | 5 | 50 | 0.232 ms | 265.4 ms | 1143× |
| sextic | 0 | 10 | 0.010 ms | 4.93 ms | 470× |
| sextic | 0 | 20 | 0.020 ms | 16.83 ms | 836× |
| sextic | 0 | 30 | 0.031 ms | 34.28 ms | 1096× |
| sextic | 0 | 40 | 0.047 ms | 60.68 ms | 1296× |
| sextic | 0 | 50 | 0.073 ms | 93.90 ms | 1293× |
| sextic | 1 | 10 | 0.011 ms | 5.09 ms | 479× |
| sextic | 1 | 20 | 0.021 ms | 17.44 ms | 813× |
| sextic | 1 | 30 | 0.038 ms | 35.46 ms | 932× |
| sextic | 1 | 40 | 0.049 ms | 61.27 ms | 1239× |
| sextic | 1 | 50 | 0.073 ms | 97.28 ms | 1341× |
| sextic | 5 | 10 | 0.011 ms | 6.13 ms | 564× |
| sextic | 5 | 20 | 0.022 ms | 20.57 ms | 932× |
| sextic | 5 | 30 | 0.033 ms | 42.00 ms | 1261× |
| sextic | 5 | 40 | 0.050 ms | 76.21 ms | 1531× |
| sextic | 5 | 50 | 0.070 ms | 115.5 ms | 1658× |
| octic | 0 | 10 | 0.0099 ms | 5.21 ms | 526× |
| octic | 0 | 20 | 0.020 ms | 17.23 ms | 878× |
| octic | 0 | 30 | 0.028 ms | 35.82 ms | 1288× |
| octic | 0 | 40 | 0.039 ms | 63.64 ms | 1632× |
| octic | 0 | 50 | 0.054 ms | 97.93 ms | 1828× |
| octic | 1 | 10 | 0.010 ms | 5.67 ms | 567× |
| octic | 1 | 20 | 0.018 ms | 18.57 ms | 1004× |
| octic | 1 | 30 | 0.028 ms | 37.11 ms | 1337× |
| octic | 1 | 40 | 0.040 ms | 66.23 ms | 1645× |
| octic | 1 | 50 | 0.064 ms | 103.7 ms | 1624× |
| octic | 5 | 10 | 0.0098 ms | 6.29 ms | 640× |
| octic | 5 | 20 | 0.018 ms | 22.15 ms | 1201× |
| octic | 5 | 30 | 0.032 ms | 45.31 ms | 1429× |
| octic | 5 | 40 | 0.044 ms | 77.80 ms | 1755× |
| octic | 5 | 50 | 0.063 ms | 118.1 ms | 1864× |
