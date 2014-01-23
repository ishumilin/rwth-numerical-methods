# Numerical Methods for PDEs — ex07 (A07)

## Goal
1D Poisson FEM (P1 / piecewise linear) for

-u'' = f on (0,1), u(0)=u(1)=0,
f(x) = pi^2 sin(pi x), exact u(x)=sin(pi x).

Use graded mesh:

x_i = (exp(alpha*i/N)-1)/(exp(alpha)-1), alpha=10.

Compute L2 error using midpoint rule and plot error vs h=max|I_i| on a log-log scale.

## Build / Run / Plot

```bash
make -C "Numerical Methods for PDEs/ex07" clean all run plot
```

Plotting requires Python + matplotlib (and numpy).
