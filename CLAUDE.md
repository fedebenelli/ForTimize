# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

ForTimize is a Fortran library that puts many optimization algorithms (unconstrained, bounded, constrained, least squares, 1-D and global) behind one API. The goal is to be the go-to minimization library in Fortran. It is still a prototype, so the API can change.

## Commands

The build uses fpm. `fpm.toml` turns on auto-discovery of tests and examples, and disables implicit typing and implicit externals.

```sh
fpm build
fpm test                                         # every program in test/
fpm test test_minimize                           # one test (the file name without .f90)
fpm test --flag "-Wall -Wextra -fcheck=all -g"   # strict check; run it before finishing a change
fpm run --example rosenbrock                     # examples live in example/
ford ford.md                                     # docs, written to doc/ford_site (gitignored); guide pages in doc/page/
```

CI (`.github/workflows/CI.yml`) runs the tests on gfortran 12–14 and Intel ifx and runs every example.

## Architecture

Every module is named `ForTimize__<area>[_<algorithm>]`. Each area has an aggregator module that re-exports its public types (for example `src/unconstrained/unconstrained.f90`), and `src/ForTimize.f90` is the facade that users `use`.

The data flow is: a user problem type → `minimize` (`src/minimize.f90`) → `Optimizer%minimize` (`src/core/optimizer.f90`) → the concrete `solve`.

- **Problems** (`src/core/problem.f90`): the user extends `Problem`, `ConstrainedProblem` or `LeastSquaresProblem`, and any data the objective needs are components of that type. There is no `class(*)` data argument; that is a deliberate design decision. Derivatives that are not overridden default to the public `fd_*` finite-difference routines, which respect bounds. `has_gradient` and `has_jacobian` mark derivatives as analytic.
- **`Optimizer%minimize`** validates the problem with `check_compatibility`, using the optimizer's `capabilities()` (bounds, constraints, least squares and so on). An unsupported problem returns `STATUS_INVALID_INPUT` with a message, never `error stop`. After validation it clips `x` into the bounds, builds an `Evaluator`, calls the deferred `solve`, and then fills in `x`, the evaluation counts, `success` and `message`.
- **`solve(self, ev, x, res)`** must evaluate the problem only through `ev` (`ev%f`, `ev%grad`, `ev%fg`, `ev%report` and `ev%exhausted`), which handles counting, the `max_fevals` budget and the user's `monitor` callback. It must leave the best point in `x` and set `res%f`, `res%n_iter` and `res%status`.
- **Reentrancy is required.** An objective may call `minimize` itself, and `test/test_minimize.f90` tests this. Solvers keep no module-level mutable state, and every procedure on the call path is declared `recursive` (gfortran's `-fcheck=all` catches violations). When wrapping legacy code that has a fixed callback signature, prefer reverse communication, or extend the upstream solver type so it holds the problem.
- **Default optimizer:** `default_optimizer` in `src/minimize.f90` picks one by problem kind. Update it whenever a better solver for a problem kind is added.

**Adding an optimizer:** add a type that extends `Optimizer` with `solve`, `capabilities` and `name`, and put its settings in components with default values. Re-export it from the area's aggregator module. Add a test against the shared problem suite in `test/problems/test_problems.f90` (known optima) using the `check` and `check_close` helpers in `test/problems/testing.f90`; each test program ends with `call finish()`. Also add an example and a row in the README's optimizer table.

External solvers are added as **pinned** fpm git dependencies (`tag`/`rev`) in pure Fortran, with no C libraries. Check each upstream's license against MPL-2.0 first. A Python/C layer is planned for later (as a `Problem` subtype holding a `c_funptr`), so keep the core free of features that would block it.

## Status

Phases 0–5 of the roadmap are done:
- the core API;
- the unconstrained solvers `NelderMead`, `GradientDescent`, `BFGS` and `LBFGS`, with a shared strong-Wolfe line search in `src/unconstrained/line_search.f90`;
- the 1-D solvers `Brent` and `GoldenSection` in `src/scalar/`;
- the wrappers of pinned dependencies in `src/bounded/`, `src/constrained/` and `src/least_squares/`: `LBFGSB` (jacobwilliams/lbfgsb, reverse communication), `SLSQP` (jacobwilliams/slsqp; the wrapper extends `slsqp_solver` to hold the evaluator) and `LevenbergMarquardt` (fortran-lang/minpack `lmder`, through a saved-and-restored module pointer, because that callback has no user argument).

Some upstream behaviour matters when wrapping: slsqp's `initialize` resets the whole extended object, so set custom components after calling it; and `lmder` makes one extra progress call (`iflag = 0`) when it terminates.

Phase 4 added PRIMA's `BOBYQA`, `NEWUOA`, `UOBYQA` and `COBYLA` (`src/derivative_free/prima.f90`), using the same saved-and-restored context pointer as `lmder`. PRIMA has no `fpm.toml` of its own, so it comes from a fork that adds one; the fork exposes `fortran/{common,bobyqa,...}` through directory symlinks in `fpm/src`, because upstream also contains duplicate modules under `classical/` and `tests/`. PRIMA's callback is called with `tr = 0` before the first iteration. COBYLA only takes `c(x) <= 0`, so each equality is passed as two inequalities. LINCOA is not wrapped, because the API has no linear constraints yet.

Phase 5 added the global methods in `src/global/`, all extending `GlobalOptimizer` (`seed`, `polish`, `local`). `DifferentialEvolution`, `ParticleSwarm` and `MultiStart` are in-house and use the seedable `RandomStream` from `src/core/random.f90` (MRG32k3a), not the intrinsic RNG. `GeneticAlgorithm` wraps jacobwilliams/pikaia, and `SimulatedAnnealing` wraps jacobwilliams/simulated-annealing; both use the bridge-type pattern. Neither upstream is reentrant, so each wrapper has a module-level `running` guard that refuses a nested run of itself. Inner local runs (polish, MultiStart) call `Optimizer%minimize(..., monitor=.false.)`, so the user's monitor only sees the global iterations. pikaia's `init` is `intent(out)`, like slsqp's; set bridge components after it. The upstream annealing code prints to `iunit` even with `iprint = 0`, so the wrapper sends that output to a scratch unit.

After Phase 5 the following were added in-house: `Praxis` (Brent's PRAXIS, ported from Burkardt's MIT-licensed f90; its Rosenbrock evaluation counts match Brent's code exactly), `CMAES` (IPOP restarts, stopped early by `restart_patience`; bounds optional, through a reflection transform), `LSHADE`, `DIRECT`/DIRECT-L (checked against Jones et al.'s published counts on Branin and Hartmann 6), `AugmentedLagrangian` (a meta-solver around a bounded optimizer, `LBFGSB` by default, with tight inner tolerances), `BoundedLevenbergMarquardt` (projected LM, the default for bounded least squares), and `ConjugateGradient` (HZ, PR+ and FR). `src/core/linalg.f90` holds a Jacobi eigensolver and a Cholesky solver, so there is no LAPACK dependency. jacobwilliams/psqp was not wrapped because of its LGPL license with extra attribution terms.

PRAXIS takes random steps, so a run on Beale from (1, 1) can end in its asymptotic valley, depending on the seed. gfortran's `random_seed(put=[s, s, ...])` gives nearly the same first draws for every `s`, so do not compare seeds that way.

Next: a scipy-like higher-level convenience layer on top of the OO API is a possible later addition. `wip/pso.f90` is the old PSO draft, superseded by `ParticleSwarm`, and is not part of the build.
