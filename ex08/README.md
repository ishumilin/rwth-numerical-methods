# Numerical Methods for PDEs — ex08 (A08)

## Goal
Finite element (P1) solution of the 1D convection–diffusion problem:

-epsilon u'' + u' = 1 on (0,1), u(0)=u(1)=0

Exact solution:

u(x) = x + (exp(x/epsilon)-1)/(1-exp(1/epsilon)).

Parameters:
- epsilon = 0.01
- Meshes corresponding to Pe = 5, 1, 0.1, 0.01, 0.001
- Compute L2 error (midpoint rule) and plot error vs h (log-log)

Additionally (Pe=5 only): compute solution with streamline diffusion stabilization delta = (c'/2) * h, with c'=1, and overplot against standard Galerkin.

## Build / Run / Plot

```bash
make -C "Numerical Methods for PDEs/ex08" clean all run plot
```

Plotting requires Python + matplotlib (and numpy).
