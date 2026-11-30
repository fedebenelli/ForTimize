---
title: User guide
---

<p align="center"><img src="../media/logo-wordmark.svg" alt="ForTimize" width="420"></p>

# User guide

## Problem types

| Type | Implement | Solved by |
|---|---|---|
| `Problem` | `f(self, x)` | every optimizer |
| `Problem` with `lb`/`ub` set | `f`, bounds | optimizers with `Capabilities%bounds` |
| `ConstrainedProblem` | `f`, `eq`, `ineq`, `n_eq`, `n_ineq` | optimizers with `Capabilities%constraints` |
| `LeastSquaresProblem` | `residuals(self, x, r)`, `m` | every optimizer; least-squares methods use the residuals directly |

The data of the problem are components of the user's type. All procedures
receive `self` with `intent(in out)`, so a problem may also keep caches or
counters.

## Derivatives

Derivatives that are not overridden are computed by finite differences:

- central differences with relative step \(\epsilon^{1/3}\),
- one-sided differences with relative step \(\epsilon^{1/2}\) next to a bound,
  so the objective is never evaluated outside `[lb, ub]`.

The routines are public (`fd_gradient`, `fd_residuals_jacobian`,
`fd_eq_jacobian`, `fd_ineq_jacobian`). They can be called to check an
analytic derivative, or from an override that is analytic only in some cases.

Override `has_gradient` (or `has_jacobian`) to return `.true.` when the
derivatives are analytic. The default optimizer selection uses it.

## Results and status codes

`minimize` returns an `OptimizeResult`:

| Status | Meaning |
|---|---|
| `STATUS_CONVERGED` | a convergence criterion was met (`success = .true.`) |
| `STATUS_MAX_ITER` | `max_iter` reached |
| `STATUS_MAX_FEVALS` | `max_fevals` reached |
| `STATUS_STOPPED_BY_USER` | `monitor` returned `.true.` |
| `STATUS_LINE_SEARCH_FAILED` | no acceptable step along the search direction |
| `STATUS_INVALID_INPUT` | invalid problem or settings, or unsupported problem kind; see `message` |
| `STATUS_SOLVER_FAILED` | algorithm-specific failure (e.g. incompatible constraints); see `message` |

`n_fevals` and `n_gevals` count the evaluations requested by the optimizer.
A finite-difference gradient counts as one gradient evaluation. The objective
calls it makes internally are not counted in `n_fevals`.

## Choosing an optimizer

- Smooth, unconstrained: `LBFGS` (or `BFGS` when small, `ConjugateGradient`
  when very large); without derivatives `BOBYQA`, `NEWUOA` or `Praxis`.
- Bounds: `LBFGSB`; without derivatives `BOBYQA`.
- Nonlinear constraints: `SLSQP` for small and medium problems,
  `AugmentedLagrangian` for large ones, `COBYLA` without derivatives.
- Least squares: `LevenbergMarquardt`, or `BoundedLevenbergMarquardt` with
  bounds.
- Many local minima: `CMAES`, `LSHADE` or `DifferentialEvolution`; `DIRECT`
  for cheap deterministic searches in low dimension; `MultiStart` around
  any local optimizer.

## Global optimization

`CMAES`, `LSHADE`, `DIRECT`, `DifferentialEvolution`, `ParticleSwarm`, `GeneticAlgorithm`,
`SimulatedAnnealing` and `MultiStart` extend `GlobalOptimizer`:

- They need finite bounds `lb`/`ub`, which define the search region, except
  `CMAES`, for which bounds are optional. The initial `x` is used as one of
  the starting points.
- `seed` sets the random stream (`DIRECT` is deterministic and ignores it). The default seed is fixed, so a run is
  reproducible; change it for a different run. The in-house methods use
  their own generator and do not touch the intrinsic `random_number`.
- With `polish = .true.` (the default) the best point is refined at the end
  by `local`, or by the optimizer `default_optimizer` chooses for the
  problem if `local` is not allocated. The local run shares the evaluation
  budget.
- `MultiStart` runs `local` from `n_starts` points (the initial `x` and a
  Latin hypercube sample) and returns the best converged result. With the
  default local optimizer it also solves constrained problems (with
  `SLSQP`).
- `monitor` is called once per iteration of the global method (a
  generation, a temperature level, or a local run for `MultiStart`), not
  during the local runs.

## Reentrancy

Optimizers keep no global state, so an objective may itself call `minimize`
(nested optimization). The exceptions are:

- `LevenbergMarquardt` and the PRIMA methods (`BOBYQA`, `NEWUOA`, `UOBYQA`,
  `COBYLA`): their upstream callbacks have no user argument, so the
  wrappers keep a module-level pointer that is saved and restored around
  each call. Nesting works, but they are not thread safe.
- `GeneticAlgorithm` and `SimulatedAnnealing`: the upstream codes are not
  reentrant. They can be nested inside other optimizers, or contain them,
  but a nested run of the same one is refused with
  `STATUS_INVALID_INPUT`. They are not thread safe.
