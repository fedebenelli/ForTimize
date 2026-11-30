module global_fixtures
   use ForTimize, only: pr, Problem, GlobalOptimizer, OptimizeResult, minimize
   implicit none

   type, extends(Problem) :: Inner
      !! g(y) = (y1 - a)^2 + (y1 - 1)^2 + y2^2, minimum (a - 1)^2 / 2
      real(pr) :: a = 0
   contains
      procedure :: f => inner_f
   end type Inner

   type, extends(Problem) :: Outer
      !! F(a) = min_y g(y; a) + (a - 3)^2, minimum at a = 7/3. The inner
      !! problem is solved with `opt`.
      class(GlobalOptimizer), allocatable :: opt
   contains
      procedure :: f => outer_f
   end type Outer

   type, extends(Problem) :: StopAt
      !! Shifted sphere that stops after `stop_at` iterations.
      integer :: stop_at = huge(1)
   contains
      procedure :: f => stopat_f
      procedure :: monitor => stopat_monitor
   end type StopAt

contains

   function inner_f(self, x) result(fx)
      class(Inner), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = (x(1) - self%a)**2 + (x(1) - 1)**2 + x(2)**2
   end function inner_f

   recursive function outer_f(self, x) result(fx)
      class(Outer), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      type(Inner) :: in
      type(OptimizeResult) :: res
      real(pr) :: y(2)
      in%a = x(1)
      in%lb = [-5._pr, -5._pr]
      in%ub = [5._pr, 5._pr]
      y = [0._pr, 0.5_pr]
      call minimize(in, y, res, self%opt)
      fx = res%f + (x(1) - 3)**2
   end function outer_f

   function stopat_f(self, x) result(fx)
      class(StopAt), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = sum((x - 1)**2)
   end function stopat_f

   logical function stopat_monitor(self, iter, x, fx) result(stop)
      class(StopAt), intent(in out) :: self
      integer, intent(in) :: iter
      real(pr), intent(in) :: x(:)
      real(pr), intent(in) :: fx
      stop = iter >= self%stop_at
   end function stopat_monitor
end module global_fixtures

program test_global
   !! Global optimizers: DifferentialEvolution, ParticleSwarm,
   !! GeneticAlgorithm, SimulatedAnnealing and MultiStart.
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf
   use ForTimize, only: pr, Optimizer, OptimizeResult, RandomStream, &
      GlobalOptimizer, DifferentialEvolution, ParticleSwarm, GeneticAlgorithm, &
      SimulatedAnnealing, MultiStart, CMAES, LSHADE, DIRECT, NelderMead, BOBYQA, minimize, &
      STATUS_INVALID_INPUT, STATUS_STOPPED_BY_USER, STATUS_MAX_FEVALS, &
      STATUS_MAX_ITER
   use test_problems, only: Sphere, Rastrigin, rastrigin_problem, Ackley, &
      ackley_problem, HS071, hs071_problem, hs071_fopt, hs071_xopt
   use global_fixtures, only: StopAt, Outer
   use testing, only: check, check_close, finish
   implicit none

   type(DifferentialEvolution) :: de
   type(ParticleSwarm) :: pso
   type(GeneticAlgorithm) :: ga
   type(SimulatedAnnealing) :: sa
   type(MultiStart) :: ms
   type(CMAES) :: cma
   type(LSHADE) :: lsh
   type(DIRECT) :: dir

   call random_stream()
   call global_minimum(de, "DifferentialEvolution")
   call global_minimum(pso, "ParticleSwarm")
   call global_minimum(ga, "GeneticAlgorithm")
   call global_minimum(sa, "SimulatedAnnealing")
   call global_minimum(ms, "MultiStart")
   call global_minimum(cma, "CMAES")
   call global_minimum(lsh, "LSHADE")
   call reproducible(de, "DifferentialEvolution")
   call reproducible(pso, "ParticleSwarm")
   call reproducible(ga, "GeneticAlgorithm")
   call reproducible(sa, "SimulatedAnnealing")
   call reproducible(cma, "CMAES")
   call reproducible(lsh, "LSHADE")
   call limits(de, "DifferentialEvolution")
   call limits(pso, "ParticleSwarm")
   call limits(ga, "GeneticAlgorithm")
   call limits(sa, "SimulatedAnnealing")
   call limits(ms, "MultiStart")
   call limits(cma, "CMAES")
   call limits(lsh, "LSHADE")
   call limits(dir, "DIRECT-L")
   call direct_checks()
   call cmaes_unbounded()
   call invalid()
   call strategies()
   call multistart_options()
   call nested(de, de, "DifferentialEvolution")
   call nested(pso, pso, "ParticleSwarm")
   call nested(ms, ms, "MultiStart")
   call nested(cma, cma, "CMAES")
   call nested(lsh, lsh, "LSHADE")
   ! PIKAIA and the annealing code are not reentrant: they can only be
   ! nested inside a different optimizer
   call nested(de, ga, "GeneticAlgorithm")
   call nested(de, sa, "SimulatedAnnealing")
   call not_reentrant(ga, "GeneticAlgorithm")
   call not_reentrant(sa, "SimulatedAnnealing")
   call finish()

contains

   subroutine random_stream()
      type(RandomStream) :: a, b
      real(pr) :: u(10000)
      integer :: i, p(10)
      call a%seed(7)
      call b%seed(7)
      do i = 1, size(u)
         u(i) = a%uniform()
      end do
      call check(all(u > 0 .and. u < 1), "RandomStream uniform in (0, 1)")
      call check_close(sum(u) / size(u), 0.5_pr, 0.01_pr, "RandomStream mean")
      call check(b%uniform() == u(1), "RandomStream same seed, same sequence")
      call b%seed(8)
      call check(b%uniform() /= u(1), "RandomStream other seed, other sequence")
      p = a%permutation(10)
      call check(all([(any(p == i), i = 1, 10)]), "RandomStream permutation")
   end subroutine random_stream

   subroutine global_minimum(opt, name)
      class(Optimizer), intent(in out) :: opt
      character(len=*), intent(in) :: name
      type(Rastrigin) :: ras
      type(Ackley) :: ack
      type(OptimizeResult) :: res
      real(pr) :: x2(2), x3(3)

      ! Local optimizers started here stop in the local minimum near (3, 3)
      ras = rastrigin_problem(2)
      x2 = [3._pr, 3._pr]
      call minimize(ras, x2, res, opt)
      call check(res%success, name // " Rastrigin converged")
      call check_close(x2, [0._pr, 0._pr], 1e-5_pr, name // " Rastrigin solution")
      call check_close(res%f, 0._pr, 1e-8_pr, name // " Rastrigin value")
      call check(res%solver(1:min(len(name), len(res%solver))) == name, &
         name // " solver name")

      ack = ackley_problem(3)
      x3 = [3.5_pr, -2.5_pr, 4._pr]
      call minimize(ack, x3, res, opt)
      call check(res%success, name // " Ackley converged")
      call check_close(x3, [0._pr, 0._pr, 0._pr], 1e-5_pr, name // " Ackley solution")
   end subroutine global_minimum

   subroutine reproducible(opt, name)
      class(GlobalOptimizer), intent(in out) :: opt
      character(len=*), intent(in) :: name
      type(Rastrigin) :: ras
      type(OptimizeResult) :: r1, r2, r3
      real(pr) :: x(2)

      ras = rastrigin_problem(2)
      opt%seed = 3
      x = [3._pr, 3._pr]
      call minimize(ras, x, r1, opt)
      x = [3._pr, 3._pr]
      call minimize(ras, x, r2, opt)
      call check(r1%n_fevals == r2%n_fevals .and. all(r1%x == r2%x), &
         name // " same seed, same run")
      opt%seed = 4
      x = [3._pr, 3._pr]
      call minimize(ras, x, r3, opt)
      call check(r1%n_fevals /= r3%n_fevals .or. any(r1%x /= r3%x), &
         name // " other seed, other run")
      opt%seed = 42
   end subroutine reproducible

   subroutine limits(opt, name)
      class(GlobalOptimizer), intent(in out) :: opt
      character(len=*), intent(in) :: name
      type(StopAt) :: prob
      type(OptimizeResult) :: res
      real(pr) :: x(2)

      prob%lb = [-5._pr, -5._pr]
      prob%ub = [5._pr, 5._pr]

      prob%stop_at = 2
      x = [4._pr, 4._pr]
      call minimize(prob, x, res, opt)
      call check(res%status == STATUS_STOPPED_BY_USER, name // " monitor stops")
      call check(res%n_iter == 2, name // " stops at the requested iteration")
      call check_close(res%f, prob%f(res%x), 0._pr, name // " res%f is f(res%x)")

      prob%stop_at = huge(1)
      opt%max_fevals = 150
      x = [4._pr, 4._pr]
      call minimize(prob, x, res, opt)
      call check(res%status == STATUS_MAX_FEVALS, name // " honours max_fevals")
      call check(res%n_fevals <= 150, name // " does not overshoot max_fevals")
      call check_close(res%f, prob%f(res%x), 0._pr, name // " res%f is f(res%x) at the budget")
      opt%max_fevals = huge(1)

      select type (opt)
       type is (MultiStart)
       class default
         opt%max_iter = 3
         opt%polish = .false.
         x = [4._pr, 4._pr]
         call minimize(prob, x, res, opt)
         call check(res%status == STATUS_MAX_ITER, name // " honours max_iter")
         call check(res%n_iter == 3, name // " runs max_iter iterations")
         opt%max_iter = 10000
         opt%polish = .true.
      end select
   end subroutine limits

   subroutine direct_checks()
      !! The minima of Rastrigin and Ackley are at the center of their
      !! usual boxes, where DIRECT samples first, so shift the boxes
      type(DIRECT) :: opt
      type(Rastrigin) :: ras
      type(Ackley) :: ack
      type(OptimizeResult) :: res, res2
      real(pr) :: x2(2), x3(3)
      integer :: k

      do k = 1, 2
         opt%locally_biased = k == 1
         ras = rastrigin_problem(2)
         ras%lb = [-5.12_pr, -3._pr]
         ras%ub = [3.7_pr, 5.12_pr]
         x2 = [3._pr, 3._pr]
         call minimize(ras, x2, res, opt)
         call check(res%success, res%solver // " Rastrigin converged")
         call check_close(x2, [0._pr, 0._pr], 1e-6_pr, res%solver // " Rastrigin solution")

         ack = ackley_problem(3)
         ack%lb = [-5._pr, -2.2_pr, -4._pr]
         ack%ub = [3._pr, 5._pr, 4.7_pr]
         x3 = [2.5_pr, 2.5_pr, 2.5_pr]
         call minimize(ack, x3, res, opt)
         call check(res%success, res%solver // " Ackley converged")
         call check_close(x3, [0._pr, 0._pr, 0._pr], 1e-6_pr, res%solver // " Ackley solution")
      end do
      call check(res%solver == "DIRECT", "DIRECT name")

      ! Deterministic: the seed does not matter
      x2 = [3._pr, 3._pr]
      opt%seed = 1
      call minimize(ras, x2, res, opt)
      x2 = [3._pr, 3._pr]
      opt%seed = 2
      call minimize(ras, x2, res2, opt)
      call check(res%n_fevals == res2%n_fevals .and. all(res%x == res2%x), &
         "DIRECT is deterministic")
   end subroutine direct_checks

   subroutine cmaes_unbounded()
      !! CMA-ES does not need bounds; ill-conditioned valley in 10-D
      use test_problems, only: Rosenbrock
      type(Rosenbrock) :: rosen
      type(CMAES) :: opt
      type(OptimizeResult) :: res
      real(pr) :: x(10)
      rosen%analytic = .false.
      x = 0
      opt%restarts = 0
      opt%polish = .false.
      opt%ftol = 1e-14_pr
      call minimize(rosen, x, res, opt)
      call check(res%success, "CMAES unbounded Rosenbrock converged")
      call check_close(x, spread(1._pr, 1, 10), 1e-5_pr, "CMAES unbounded Rosenbrock")
      call check(res%n_gevals == 0, "CMAES uses no gradients")
   end subroutine cmaes_unbounded

   subroutine invalid()
      type(Sphere) :: sph
      type(OptimizeResult) :: res
      real(pr) :: x(2)

      x = [1._pr, 1._pr]
      call minimize(sph, x, res, de)
      call check(res%status == STATUS_INVALID_INPUT, "global optimizers require bounds")

      sph%lb = [-1._pr, -ieee_value(1._pr, ieee_positive_inf)]
      sph%ub = [1._pr, 1._pr]
      call minimize(sph, x, res, pso)
      call check(res%status == STATUS_INVALID_INPUT, "global optimizers require finite bounds")

      sph%lb = [-1._pr, -1._pr]
      de%strategy = "nonsense"
      call minimize(sph, x, res, de)
      call check(res%status == STATUS_INVALID_INPUT, "DifferentialEvolution unknown strategy")
      de%strategy = "best1bin"
   end subroutine invalid

   subroutine strategies()
      type(DifferentialEvolution) :: opt
      type(Rastrigin) :: ras
      type(OptimizeResult) :: res
      real(pr) :: x(2)
      character(len=20) :: names(2) = [character(len=20) :: "rand1bin", "currenttobest1bin"]
      integer :: i

      ras = rastrigin_problem(2)
      do i = 1, size(names)
         opt%strategy = names(i)
         x = [3._pr, 3._pr]
         call minimize(ras, x, res, opt)
         call check(res%success, "DifferentialEvolution " // trim(names(i)) // " converged")
         call check_close(x, [0._pr, 0._pr], 1e-5_pr, "DifferentialEvolution " // trim(names(i)))
      end do

      opt%strategy = "best1bin"
      opt%polish = .false.
      x = [3._pr, 3._pr]
      call minimize(ras, x, res, opt)
      call check(res%success, "DifferentialEvolution without polish converged")
      ! Without polishing, DE can stop in a neighbouring local minimum (about
      ! 1 seed in 10 here), so only check it ended near one: Rastrigin's local
      ! minima are close to the integer points
      call check(all(abs(x - nint(x)) < 1e-2_pr), "DifferentialEvolution without polish is near a local minimum")
   end subroutine strategies

   subroutine multistart_options()
      type(MultiStart) :: opt
      type(HS071) :: prob
      type(Rastrigin) :: ras
      type(OptimizeResult) :: res
      real(pr) :: x4(4), x2(2)

      prob = hs071_problem()
      x4 = [1._pr, 5._pr, 5._pr, 1._pr]
      opt%n_starts = 5
      call minimize(prob, x4, res, opt)
      call check(res%success, "MultiStart HS071 converged")
      call check_close(res%f, hs071_fopt, 1e-6_pr, "MultiStart HS071 objective")
      call check_close(x4, hs071_xopt, 1e-4_pr, "MultiStart HS071 solution")
      call check(res%n_iter == 5, "MultiStart runs n_starts local searches")

      allocate (NelderMead :: opt%local)
      ras = rastrigin_problem(2)
      x2 = [3._pr, 3._pr]
      call minimize(ras, x2, res, opt)
      call check(res%status == STATUS_INVALID_INPUT, "MultiStart local must support bounds")

      deallocate (opt%local)
      allocate (BOBYQA :: opt%local)
      opt%n_starts = 30
      call minimize(ras, x2, res, opt)
      call check(res%solver == "MultiStart(BOBYQA)", "MultiStart solver name")
      call check_close(x2, [0._pr, 0._pr], 1e-5_pr, "MultiStart with BOBYQA")
   end subroutine multistart_options

   subroutine nested(outer_opt, inner_opt, name)
      !! The objective minimized by `outer_opt` runs `inner_opt`
      class(GlobalOptimizer), intent(in out) :: outer_opt
      class(GlobalOptimizer), intent(in) :: inner_opt
      character(len=*), intent(in) :: name
      type(Outer) :: prob
      type(OptimizeResult) :: res
      real(pr) :: a(1)

      allocate (prob%opt, source=inner_opt)
      select type (inner => prob%opt)
       type is (MultiStart)
         inner%n_starts = 3
       type is (SimulatedAnnealing)
         inner%cycles = 1
       type is (CMAES)
         inner%restarts = 0
      end select
      select type (outer_opt)
       type is (MultiStart)
         outer_opt%n_starts = 3
      end select
      prob%lb = [0._pr]
      prob%ub = [5._pr]
      a = 0.5_pr
      call minimize(prob, a, res, outer_opt)
      call check(res%success, "nested " // name // " converged")
      call check_close(a(1), 7._pr / 3._pr, 1e-4_pr, "nested " // name // " solution")
      select type (outer_opt)
       type is (MultiStart)
         outer_opt%n_starts = 20
      end select
   end subroutine nested

   subroutine not_reentrant(opt, name)
      !! A nested run of the same non-reentrant optimizer is refused
      class(GlobalOptimizer), intent(in out) :: opt
      character(len=*), intent(in) :: name
      type(Outer) :: prob
      type(OptimizeResult) :: res
      real(pr) :: a(1)

      allocate (prob%opt, source=opt)
      prob%lb = [0._pr]
      prob%ub = [5._pr]
      a = 0.5_pr
      opt%max_fevals = 3
      opt%polish = .false.
      call minimize(prob, a, res, opt)
      call check(res%f > 1e100_pr, name // " refuses a nested run of itself")
      opt%max_fevals = huge(1)
      opt%polish = .true.
   end subroutine not_reentrant
end program test_global
