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
| quartic | 0 | 20 | 0.028 ms | 16.34 ms | 578× |
| quartic | 0 | 30 | 0.051 ms | 33.88 ms | 664× |
| quartic | 0 | 40 | 0.082 ms | 64.66 ms | 791× |
| quartic | 0 | 50 | 0.123 ms | 109.6 ms | 894× |
| quartic | 1 | 10 | 0.014 ms | 5.14 ms | 367× |
| quartic | 1 | 20 | 0.028 ms | 16.85 ms | 594× |
| quartic | 1 | 30 | 0.051 ms | 34.78 ms | 677× |
| quartic | 1 | 40 | 0.081 ms | 62.25 ms | 767× |
| quartic | 1 | 50 | 0.124 ms | 105.3 ms | 849× |
| quartic | 5 | 10 | 0.014 ms | 6.01 ms | 432× |
| quartic | 5 | 20 | 0.029 ms | 21.47 ms | 736× |
| quartic | 5 | 30 | 0.052 ms | 43.76 ms | 837× |
| quartic | 5 | 40 | 0.084 ms | 75.40 ms | 901× |
| quartic | 5 | 50 | 0.130 ms | 126.8 ms | 978× |
| mixed_parity | 0 | 10 | 0.018 ms | 7.31 ms | 411× |
| mixed_parity | 0 | 20 | 0.043 ms | 27.25 ms | 635× |
| mixed_parity | 0 | 30 | 0.083 ms | 68.39 ms | 829× |
| mixed_parity | 0 | 40 | 0.140 ms | 130.1 ms | 929× |
| mixed_parity | 0 | 50 | 0.225 ms | 218.5 ms | 970× |
| mixed_parity | 1 | 10 | 0.019 ms | 7.52 ms | 399× |
| mixed_parity | 1 | 20 | 0.040 ms | 29.02 ms | 722× |
| mixed_parity | 1 | 30 | 0.084 ms | 69.58 ms | 829× |
| mixed_parity | 1 | 40 | 0.145 ms | 130.8 ms | 902× |
| mixed_parity | 1 | 50 | 0.220 ms | 222.3 ms | 1010× |
| mixed_parity | 5 | 10 | 0.018 ms | 8.73 ms | 486× |
| mixed_parity | 5 | 20 | 0.041 ms | 34.15 ms | 825× |
| mixed_parity | 5 | 30 | 0.080 ms | 86.75 ms | 1090× |
| mixed_parity | 5 | 40 | 0.138 ms | 159.4 ms | 1152× |
| mixed_parity | 5 | 50 | 0.225 ms | 265.4 ms | 1180× |
| sextic | 0 | 10 | 0.011 ms | 4.93 ms | 468× |
| sextic | 0 | 20 | 0.019 ms | 16.83 ms | 884× |
| sextic | 0 | 30 | 0.030 ms | 34.28 ms | 1143× |
| sextic | 0 | 40 | 0.046 ms | 60.68 ms | 1332× |
| sextic | 0 | 50 | 0.063 ms | 93.90 ms | 1485× |
| sextic | 1 | 10 | 0.010 ms | 5.09 ms | 497× |
| sextic | 1 | 20 | 0.019 ms | 17.44 ms | 915× |
| sextic | 1 | 30 | 0.030 ms | 35.46 ms | 1165× |
| sextic | 1 | 40 | 0.046 ms | 61.27 ms | 1336× |
| sextic | 1 | 50 | 0.064 ms | 97.28 ms | 1520× |
| sextic | 5 | 10 | 0.010 ms | 6.13 ms | 598× |
| sextic | 5 | 20 | 0.019 ms | 20.57 ms | 1065× |
| sextic | 5 | 30 | 0.031 ms | 42.00 ms | 1348× |
| sextic | 5 | 40 | 0.047 ms | 76.21 ms | 1629× |
| sextic | 5 | 50 | 0.067 ms | 115.5 ms | 1726× |
| octic | 0 | 10 | 0.0096 ms | 5.21 ms | 544× |
| octic | 0 | 20 | 0.017 ms | 17.23 ms | 1031× |
| octic | 0 | 30 | 0.027 ms | 35.82 ms | 1350× |
| octic | 0 | 40 | 0.036 ms | 63.64 ms | 1754× |
| octic | 0 | 50 | 0.050 ms | 97.93 ms | 1951× |
| octic | 1 | 10 | 0.0097 ms | 5.67 ms | 585× |
| octic | 1 | 20 | 0.017 ms | 18.57 ms | 1106× |
| octic | 1 | 30 | 0.027 ms | 37.11 ms | 1380× |
| octic | 1 | 40 | 0.037 ms | 66.23 ms | 1807× |
| octic | 1 | 50 | 0.051 ms | 103.7 ms | 2036× |
| octic | 5 | 10 | 0.0097 ms | 6.29 ms | 651× |
| octic | 5 | 20 | 0.017 ms | 22.15 ms | 1300× |
| octic | 5 | 30 | 0.027 ms | 45.31 ms | 1669× |
| octic | 5 | 40 | 0.037 ms | 77.80 ms | 2084× |
| octic | 5 | 50 | 0.053 ms | 118.1 ms | 2247× |
