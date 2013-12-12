# Numerical Methods for PDEs — ex05 (A05)

## Goal
Solve the periodic nonlinear conservation law (Burgers):

u_t + (f(u))_x = 0,   f(u)=u^2/2

using the numerical flux

fhat_{i+1/2} = 0.5*(f(u_{i+1})+f(u_i)) - 0.5*alpha_{i+1/2}*(u_{i+1}-u_i)

and the fully discrete update with adaptive timestep from the canonical form coefficients:

tau <= min_i h / (c_{i,i-1} + c_{i,i+1})

where

c_{i,i+1} = 0.5*(alpha_{i+1/2} - a_{i+1/2})
c_{i,i-1} = 0.5*(alpha_{i-1/2} + a_{i-1/2})

and

a_{i+1/2} = (f(u_{i+1})-f(u_i))/(u_{i+1}-u_i)  if u_{i+1}!=u_i, else f'(u_i).

## Runs
We run until T=1 for:
- N=100 and N=1000
- alpha = |a| and alpha = 2|a|
- Problem 1: phi(x)=1+0.5*sin(2*pi*x)
- Problem 2: step-like initial condition on [0,1)

## Build / Run / Plot

```bash
make -C "Numerical Methods for PDEs/ex05" clean all run plot
```

Plotting requires Python + matplotlib (and numpy).

## Outputs
CSV + PNG plots in `output/`.
