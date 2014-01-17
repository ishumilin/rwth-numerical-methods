# Numerical Methods for PDEs — ex06 (A06)

## Goal
Implement a 1D finite-volume solver for the Euler equations (shock tube) on x in [0,1] using explicit forward Euler in time.

Two numerical fluxes are provided:
1) Local Lax–Friedrichs / Rusanov-type scalar diffusion (sheet eq. 5)
2) Roe flux with |A_Roe| = R|Lambda|R^{-1} (sheet eq. 6)

We run to T=0.2 with N=100 and N=1000 and plot density, velocity, and pressure.

## Build / Run / Plot

```bash
make -C "Numerical Methods for PDEs/ex06" clean all run plot
```

Plotting requires Python + matplotlib (and numpy).

## Outputs
CSV files and PNG plots in `output/`.
