<p align="center"><img src="doc/media/logo-wordmark.svg" alt="ForTimize" width="480"></p>

# ForTimize

[![Fortran](https://img.shields.io/badge/Fortran-734f96?logo=fortran&style=flat)](https://fortran-lang.org)
[![fpm](https://img.shields.io/badge/fpm-Fortran_package_manager-734f96)](https://fpm.fortran-lang.org)
[![Documentation](https://img.shields.io/badge/ford-Documentation%20-blueviolet.svg)](https://fedebenelli.github.io/ForTimize/)
[![License: MPL 2.0](https://img.shields.io/badge/License-MPL_2.0-brightgreen.svg)](https://github.com/fedebenelli/ForTimize/blob/master/LICENSE)
[![CI](https://github.com/fedebenelli/ForTimize/actions/workflows/CI.yml/badge.svg)](https://github.com/fedebenelli/ForTimize/actions/workflows/CI.yml)
[![codecov](https://codecov.io/gh/fedebenelli/ForTimize/graph/badge.svg?token=IDJYKV8XK6)](https://codecov.io/gh/fedebenelli/ForTimize)

One API for optimization in Fortran.

## Motivation
Fortran has a huge ecosystem of optimization libraries, but they are
scattered, with different APIs and different ways to define the objective
function. ForTimize defines a problem once and solves it with any algorithm
that supports it, so switching algorithms is a one-line change.

## Disclaimer
This is still a prototype, so the API can change.

## Usage

Add it to your `fpm.toml`:

```toml
[dependencies]
ForTimize = { git = "https://github.com/fedebenelli/ForTimize" }
```

### Define the problem
A problem is a derived type that extends `Problem` and implements the
objective `f`. Any data the objective needs are components of the type.

```fortran
module my_problem
   use ForTimize, only: pr, Problem
   implicit none

   type, extends(Problem) :: Rosenbrock
      real(pr) :: a = 1, b = 100
   contains
      procedure :: f
   end type

contains

   function f(self, x) result(fx)
      class(Rosenbrock), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = (self%a - x(1))**2 + self%b * (x(2) - x(1)**2)**2
   end function
end module
```

Optionally the type can override:

| Procedure | Purpose | Default |
|---|---|---|
| `grad(self, x, g)` + `has_gradient(self)` | analytic gradient | finite differences (`fd_gradient`) |
| `fg(self, x, f, g)` | objective and gradient together | calls `f` and `grad` |
| `monitor(self, iter, x, fx)` | follow the progress, return `.true.` to stop | does nothing |

Bounds are set with the `lb` and `ub` components.

Other kinds of problems extend:

- `ConstrainedProblem`: set `n_eq` and `n_ineq` and implement `eq(self, x, h)`
  (\(h(x) = 0\)) and `ineq(self, x, g)` (\(g(x) \le 0\)).
- `LeastSquaresProblem`: set `m` and implement `residuals(self, x, r)`.
  The objective \(\frac{1}{2}\|r\|^2\) and its gradient come from the
  residuals.

### Solve it

```fortran
program main
   use ForTimize, only: pr, minimize, OptimizeResult, NelderMead
   use my_problem, only: Rosenbrock
   implicit none

   type(Rosenbrock) :: prob
   type(NelderMead) :: nm
   type(OptimizeResult) :: res
   real(pr) :: x(2)

   x = [-1.2_pr, 1._pr]
   call minimize(prob, x, res)       ! a suitable optimizer is chosen

   x = [-1.2_pr, 1._pr]
   nm%ftol = 1e-10_pr
   call minimize(prob, x, res, nm)   ! or give one explicitly
   call res%print()
end program
```

On exit `x` holds the solution. `res` (`OptimizeResult`) also has `f`,
`status` (`STATUS_*` constants), `success`, `message`, `n_iter`, `n_fevals`
and `n_gevals`. All optimizers share the settings `max_iter`, `max_fevals`,
`ftol`, `xtol` and `gtol`.

If an optimizer cannot solve the problem (for example, the problem has bounds
and the optimizer does not support them) `minimize` returns
`STATUS_INVALID_INPUT` with an explanation in `res%message`.

More examples are in the `example` directory (`fpm run --example <name>`).

## Optimizers

| Optimizer | Problems | Derivatives |
|---|---|---|
| `NelderMead` | unconstrained | none |
| `GradientDescent` | unconstrained | gradient |
| `BFGS` | unconstrained, small/medium size | gradient |
| `LBFGS` | unconstrained, any size | gradient |
| `ConjugateGradient` | unconstrained, very large size (Hager-Zhang, PR+ or FR) | gradient |
| `Brent` | 1-D, bounded | none |
| `GoldenSection` | 1-D, bounded, also non-smooth | none |
| `LBFGSB` | bounds | gradient |
| `SLSQP` | bounds, equality and inequality constraints | gradient, constraint Jacobians |
| `AugmentedLagrangian` | bounds, equality and inequality constraints; large problems (inner `LBFGSB` by default, any bounded optimizer) | those of the inner optimizer |
| `LevenbergMarquardt` | least squares (`m >= n`) | Jacobian of the residuals |
| `BoundedLevenbergMarquardt` | least squares, bounds | Jacobian of the residuals |
| `BOBYQA` | unconstrained or bounds | none |
| `NEWUOA` | unconstrained | none |
| `UOBYQA` | unconstrained, small size | none |
| `COBYLA` | bounds, equality and inequality constraints | none |
| `Praxis` | unconstrained | none |
| `DifferentialEvolution` | global, finite bounds | none |
| `LSHADE` | global, finite bounds (adaptive DE, CEC 2014 winner) | none |
| `ParticleSwarm` | global, finite bounds | none |
| `GeneticAlgorithm` | global, finite bounds | none |
| `SimulatedAnnealing` | global, finite bounds | none |
| `CMAES` | global (IPOP-CMA-ES); bounds optional | none |
| `DIRECT` | global, finite bounds; deterministic (DIRECT-L by default) | none |
| `MultiStart` | global, finite bounds; whatever its local optimizer solves (by default also constraints) | those of the local optimizer |

"Gradient" means the optimizer uses it: the gradient is computed by finite
differences when the problem does not provide an analytic one.

When no optimizer is given, `minimize` chooses one:

| Problem | Optimizer |
|---|---|
| nonlinear constraints | `SLSQP` |
| least squares with bounds | `BoundedLevenbergMarquardt` |
| 1-D with bounds | `Brent` |
| bounds, analytic gradient | `LBFGSB` |
| bounds, no analytic gradient | `BOBYQA` |
| least squares | `LevenbergMarquardt` |
| unconstrained, analytic gradient | `LBFGS` |
| unconstrained, no analytic gradient | `BOBYQA` (`NelderMead` if 1-D) |

The global optimizers are never chosen automatically. They search the box
given by `lb` and `ub` (the initial `x` is one of their starting points), take
a `seed` (fixed by default, so runs are reproducible), and by default refine
their best point with a local optimizer (`polish`, `local`):

```fortran
type(DifferentialEvolution) :: de
prob%lb = [-5, -5]
prob%ub = [5, 5]
call minimize(prob, x, res, de)
```

Planned: linear constraints (LINCOA).

### Credits
Some optimizers wrap established implementations, fetched by fpm as
dependencies:

| Optimizer | Upstream | License |
|---|---|---|
| `LBFGSB` | [jacobwilliams/lbfgsb](https://github.com/jacobwilliams/lbfgsb) | BSD-3 |
| `SLSQP` | [jacobwilliams/slsqp](https://github.com/jacobwilliams/slsqp) | BSD-3 |
| `LevenbergMarquardt` | [fortran-lang/minpack](https://github.com/fortran-lang/minpack) | MIT |
| `BOBYQA`, `NEWUOA`, `UOBYQA`, `COBYLA` | [libprima/prima](https://github.com/libprima/prima) (fpm-packaged fork) | BSD-3 |
| `GeneticAlgorithm` | [jacobwilliams/pikaia](https://github.com/jacobwilliams/pikaia) | BSD-3 |
| `SimulatedAnnealing` | [jacobwilliams/simulated-annealing](https://github.com/jacobwilliams/simulated-annealing) | BSD-3 |

`NelderMead` is adapted from John Burkardt's
[ASA047](https://people.math.sc.edu/Burkardt/f_src/asa047/asa047.html)
(GNU LGPL), and `Praxis` (Brent's principal axis method) from his
[PRAXIS](https://people.sc.fsu.edu/~jburkardt/f_src/praxis/praxis.html)
translation of Brent's code (MIT).

## How to add an algorithm
Extend `Optimizer` and implement `solve` and `capabilities`. `solve`
evaluates the problem only through the `Evaluator` it receives, which counts
evaluations and forwards the user monitor. It must leave the best point in
`x` and set `res%f`, `res%n_iter` and `res%status`.

```fortran
module my_new_optimizer
   use ForTimize, only: pr, Optimizer, Capabilities, Evaluator, &
      OptimizeResult, STATUS_CONVERGED
   implicit none

   type, extends(Optimizer) :: MyAlgorithm
   contains
      procedure :: solve
      procedure :: capabilities
   end type

contains

   function capabilities(self) result(caps)
      class(MyAlgorithm), intent(in) :: self
      type(Capabilities) :: caps
      caps%bounds = .true.  ! what the algorithm supports
   end function

   recursive subroutine solve(self, ev, x, res)
      class(MyAlgorithm), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res
      ! ... use ev%f(x), ev%grad(x, g), ev%report(iter, x, f), ev%exhausted()
      res%status = STATUS_CONVERGED
   end subroutine
end module
```
