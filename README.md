# Exponential integrators for the Allen–Cahn equation

MATLAB code from my Bachelor's thesis in Mathematics (University of Bologna, 2026, supervised by Prof. Valeria Simoncini).

It compares two exponential integrators, **Exponential Euler** and **Rosenbrock–Euler**, on a stiff reaction-diffusion problem. Exponential integrators handle the stiff linear part with the matrix exponential, so the time step is not limited by it the way it is for explicit methods.

## The problem

The Allen–Cahn equation, shifted so that the boundary values are zero:

$$u_t = \varepsilon u_{xx} + (u + x) - (u + x)^3, \qquad x \in [-1, 1], \quad t \in [0, 3], \quad \varepsilon = 0.01$$

Finite differences in space turn it into a stiff system $u' = Au + g(u)$.

## The methods

With $k$ the time step and $\varphi_1(z) = (e^z - 1)/z$:

| Method | Linear part used | Order | Matrix exponentials |
| --- | --- | --- | --- |
| Exponential Euler | $A$, fixed | 1 | one in total |
| Rosenbrock–Euler | the Jacobian, updated at every step | 2 | one per step |

## Results

Both methods converge at the order that theory predicts:

![Error against time step for both methods](figures/convergence.png)

Rosenbrock–Euler is far more accurate for the same time step, but each step costs more. The comparison by CPU time shows the trade-off:

![Error against CPU time for both methods](figures/work-precision.png)

- **Exponential Euler** is faster when an error of about 3e-5 or larger is enough.
- **Rosenbrock–Euler** pays off at high accuracy: it reaches an error of about 2e-8, and its error falls faster as the time spent grows.

The errors are measured against a Rosenbrock–Euler solution with a much smaller time step. Plot labels and code comments are in Italian.

## How to run

You need MATLAB R2020a or newer. Open this folder in MATLAB and run:

```matlab
main
```

It solves the equation with both methods, prints the convergence tables and draws the plots. The full run takes several minutes, because the reference solution uses 20,480 time points.

## Files

| File | Purpose |
| --- | --- |
| `main.m` | Runs everything |
| `EuleroExp.m` | Exponential Euler |
| `RosenbrockEulero1.m` | Rosenbrock–Euler |
| `phi1.m` | Computes $\varphi_1(A)b$ with one augmented matrix exponential |
| `OrdineConvTemporale.m`, `OrdineConvSpazio.m` | Convergence tests in time and space |
| `ConfrontoLavoroPrecisione.m` | Accuracy and CPU-time comparison |
| `GraficoOrdineTemporale.m`, `GraficoOrdineSpaziale.m` | Plots |

## Main reference

M. Hochbruck and A. Ostermann, *Exponential integrators*, Acta Numerica 19 (2010).
