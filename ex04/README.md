# Numerical Methods for PDEs — ex04 (A04)

## Goal
Implement **Lax–Friedrichs** and **Lax–Wendroff** schemes for the linear advection equation:

u_t + a u_x = 0

on a periodic domain x in [0,1).

## Setup (as in sheet)
- a = 1
- nu = a*tau/h = 0.9
- Grid: N points, x_i = i/N, i=0..N-1
- Time steps: M = int(N/nu) (approximately to t≈1)

### Test 1 (smooth)
Initial condition u(x,0) = sin(2*pi*x).
Run for N = 10, 100, 1000 and compute an error norm at final time.

### Test 2 (discontinuous)
Initial condition u(x,0) = 1 for x<0.5 else 0 (periodic extension).
Plot final numerical solution and overplot the exact solution.

## Build

```bash
make -C "Numerical Methods for PDEs/ex04"
```

## Run

```bash
make -C "Numerical Methods for PDEs/ex04" run
make -C "Numerical Methods for PDEs/ex04" plot
```

Plotting requires Python + matplotlib (and numpy).

## Outputs
- `output/test1_errors.csv` + `output/test1_errors.png`
- `output/test2_step_LF.csv`, `output/test2_step_LW.csv` + `output/test2_step.png`
