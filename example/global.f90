!! Find the global minimum of the Rastrigin function, which has a local
!! minimum at every point of an integer grid.
!!
!! A local optimizer started at (3.2, -2.8, 1.1, 4) stops in a nearby local
!! minimum. The global optimizers search the whole box given by the bounds,
!! then refine their best point with a local optimizer (`polish`). None of
!! them is guaranteed to find the global minimum: with their default
!! settings some stop in a local one on this problem.
module rastrigin_problem
   use ForTimize, only: pr, Problem
   implicit none

   type, extends(Problem) :: Rastrigin
      !! Minimum f = 0 at x = 0
   contains
      procedure :: f
   end type Rastrigin

contains

   function f(self, x) result(fx)
      class(Rastrigin), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      real(pr), parameter :: pi = acos(-1._pr)
      fx = 10 * size(x) + sum(x**2 - 10 * cos(2 * pi * x))
   end function f
end module rastrigin_problem

program global
   use ForTimize, only: pr, minimize, Optimizer, OptimizeResult, BOBYQA, &
      DifferentialEvolution, ParticleSwarm, GeneticAlgorithm, &
      SimulatedAnnealing, MultiStart, CMAES, LSHADE, DIRECT
   use rastrigin_problem, only: Rastrigin
   implicit none

   integer, parameter :: n = 4
   type(Rastrigin) :: prob
   type(BOBYQA) :: local
   type(DifferentialEvolution) :: de
   type(ParticleSwarm) :: pso
   type(GeneticAlgorithm) :: ga
   type(SimulatedAnnealing) :: sa
   type(MultiStart) :: ms
   type(CMAES) :: cma
   type(LSHADE) :: lsh
   type(DIRECT) :: dir

   ! The box is not centered at the minimum, which would favour DIRECT
   prob%lb = [-5.12_pr, -4._pr, -3.3_pr, -5.12_pr]
   prob%ub = [4.1_pr, 5.12_pr, 5.12_pr, 3.6_pr]
   ms%n_starts = 100

   print '(a22, a8, a8, a10, a14)', "optimizer", "success", "n_iter", "n_fevals", "f"
   call run(local)
   call run(de)
   call run(pso)
   call run(ga)
   call run(sa)
   call run(ms)
   call run(cma)
   call run(lsh)
   call run(dir)

contains

   subroutine run(opt)
      class(Optimizer), intent(in out) :: opt
      type(OptimizeResult) :: res
      real(pr) :: x(n)
      x = [3.2_pr, -2.8_pr, 1.1_pr, 4._pr]
      call minimize(prob, x, res, opt)
      print '(a22, l8, i8, i10, es14.4)', res%solver, res%success, res%n_iter, &
         res%n_fevals, res%f
   end subroutine run
end program global
