module derivative_free_fixtures
   use ForTimize, only: pr, Problem, ConstrainedProblem, OptimizeResult, &
      BOBYQA, Praxis, minimize
   implicit none

   type, extends(ConstrainedProblem) :: Circle
      !! min x1 + x2 s.t. x1^2 + x2^2 = 2, solution (-1, -1)
   contains
      procedure :: f => circle_f
      procedure :: eq => circle_eq
   end type Circle

   type, extends(Problem) :: Inner
      !! g(y) = (y1 - a)^2 + (y1 - 1)^2 + y2^2, minimum (a - 1)^2 / 2
      real(pr) :: a = 0
   contains
      procedure :: f => inner_f
   end type Inner

   type, extends(Problem) :: Outer
      !! F(a) = min_y g(y; a) + (a - 3)^2, minimum at a = 7/3
   contains
      procedure :: f => outer_f
   end type Outer

   type, extends(Problem) :: PraxisOuter
      !! Same as `Outer`, with Praxis at both levels
   contains
      procedure :: f => praxis_outer_f
   end type PraxisOuter

   type, extends(Problem) :: Stopper
      !! Sphere that stops after `stop_at` iterations.
      integer :: stop_at = huge(1)
   contains
      procedure :: f => stopper_f
      procedure :: monitor => stopper_monitor
   end type Stopper

contains

   function circle_f(self, x) result(fx)
      class(Circle), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = x(1) + x(2)
   end function circle_f

   subroutine circle_eq(self, x, h)
      class(Circle), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: h(:)
      h(1) = x(1)**2 + x(2)**2 - 2
   end subroutine circle_eq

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
      type(BOBYQA) :: opt
      type(OptimizeResult) :: res
      real(pr) :: y(2)
      in%a = x(1)
      y = [0._pr, 0.5_pr]
      opt%xtol = 1e-10_pr
      call minimize(in, y, res, opt)
      fx = res%f + (x(1) - 3)**2
   end function outer_f

   recursive function praxis_outer_f(self, x) result(fx)
      class(PraxisOuter), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      type(Inner) :: in
      type(Praxis) :: opt
      type(OptimizeResult) :: res
      real(pr) :: y(2)
      in%a = x(1)
      y = [0._pr, 0.5_pr]
      opt%xtol = 1e-10_pr
      call minimize(in, y, res, opt)
      fx = res%f + (x(1) - 3)**2
   end function praxis_outer_f

   function stopper_f(self, x) result(fx)
      class(Stopper), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = sum(x**2)
   end function stopper_f

   logical function stopper_monitor(self, iter, x, fx) result(stop)
      class(Stopper), intent(in out) :: self
      integer, intent(in) :: iter
      real(pr), intent(in) :: x(:)
      real(pr), intent(in) :: fx
      stop = iter >= self%stop_at
   end function stopper_monitor
end module derivative_free_fixtures

program test_derivative_free
   !! PRIMA methods: BOBYQA, NEWUOA, UOBYQA and COBYLA.
   use ForTimize, only: pr, Optimizer, OptimizeResult, BOBYQA, NEWUOA, UOBYQA, &
      COBYLA, Praxis, NelderMead, minimize, STATUS_STOPPED_BY_USER, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_INVALID_INPUT
   use test_problems, only: Rosenbrock, Beale, Sphere, HS071, hs071_problem, &
      hs071_fopt, hs071_xopt
   use derivative_free_fixtures, only: Circle, Outer, Stopper, PraxisOuter
   use testing, only: check, check_close, finish
   implicit none

   type(BOBYQA) :: bob
   type(NEWUOA) :: newu
   type(UOBYQA) :: uob
   type(COBYLA) :: cob
   type(Praxis) :: prx

   call unconstrained(bob, "BOBYQA")
   call unconstrained(newu, "NEWUOA")
   call unconstrained(uob, "UOBYQA")
   call praxis_checks()
   call bounded()
   call constrained()
   call limits()
   call nested()
   call finish()

contains

   subroutine unconstrained(opt, name)
      class(Optimizer), intent(in out) :: opt
      character(len=*), intent(in) :: name
      type(Rosenbrock) :: rosen
      type(Beale) :: bea
      type(OptimizeResult) :: res
      real(pr) :: x(2)

      rosen%analytic = .false.
      x = [-1.2_pr, 1._pr]
      call minimize(rosen, x, res, opt)
      call check(res%success, name//" Rosenbrock converged")
      call check_close(x, [1._pr, 1._pr], 1e-6_pr, name//" Rosenbrock")
      call check(res%n_fevals < 1000, name//" Rosenbrock evaluations")
      call check(res%n_gevals == 0, name//" uses no gradients")

      x = [1._pr, 1._pr]
      call minimize(bea, x, res, opt)
      call check(res%success, name//" Beale converged")
      call check_close(x, [3._pr, 0.5_pr], 1e-6_pr, name//" Beale")
   end subroutine unconstrained

   subroutine bounded()
      type(Sphere) :: sph
      type(Rosenbrock) :: rosen
      type(OptimizeResult) :: res
      real(pr) :: x(3), x2(2)

      sph%lb = [1._pr, -1._pr, -5._pr]
      sph%ub = [3._pr, 1._pr, -2._pr]
      x = [2._pr, 0.5_pr, -3._pr]
      call minimize(sph, x, res, bob)
      call check(res%success, "BOBYQA active bounds converged")
      call check_close(x, [1._pr, 0._pr, -2._pr], 1e-6_pr, "BOBYQA active bounds")

      rosen%analytic = .false.
      rosen%lb = [-2._pr, -2._pr]
      rosen%ub = [0.5_pr, 2._pr]
      x2 = [-1.2_pr, 1._pr]
      call minimize(rosen, x2, res, bob)
      call check_close(x2, [0.5_pr, 0.25_pr], 1e-6_pr, "BOBYQA Rosenbrock with active bound")

      x2 = [-1.2_pr, 1._pr]
      call minimize(rosen, x2, res)
      call check(res%solver == "BOBYQA", "default for bounds without gradient is BOBYQA")
   end subroutine bounded

   subroutine constrained()
      type(HS071) :: prob
      type(Circle) :: circ
      type(OptimizeResult) :: res
      real(pr) :: x(4), x2(2)

      prob = hs071_problem()
      x = [1._pr, 5._pr, 5._pr, 1._pr]
      call minimize(prob, x, res, cob)
      call check(res%success, "COBYLA HS071 converged")
      call check_close(res%f, hs071_fopt, 1e-5_pr, "COBYLA HS071 objective")
      call check_close(x, hs071_xopt, 1e-4_pr, "COBYLA HS071 solution")

      circ%n_eq = 1
      x2 = [-0.5_pr, -1.5_pr]
      call minimize(circ, x2, res, cob)
      call check(res%success, "COBYLA equality constraint converged")
      call check_close(x2, [-1._pr, -1._pr], 1e-5_pr, "COBYLA equality constraint")
   end subroutine constrained

   subroutine limits()
      type(Stopper) :: prob
      type(BOBYQA) :: opt
      type(OptimizeResult) :: res
      real(pr) :: x(3)

      prob%stop_at = 3
      x = [1._pr, 2._pr, 3._pr]
      call minimize(prob, x, res, opt)
      call check(res%status == STATUS_STOPPED_BY_USER, "PRIMA monitor stops")
      call check(res%n_iter == 3, "PRIMA stops at the requested iteration")

      prob%stop_at = huge(1)
      opt%max_iter = 4
      x = [1._pr, 2._pr, 3._pr]
      call minimize(prob, x, res, opt)
      call check(res%status == STATUS_MAX_ITER, "PRIMA honours max_iter")

      opt%max_iter = 1000
      opt%max_fevals = 12
      x = [1._pr, 2._pr, 3._pr]
      call minimize(prob, x, res, opt)
      call check(res%status == STATUS_MAX_FEVALS, "PRIMA honours max_fevals")
      call check(res%n_fevals <= 12, "PRIMA does not overshoot max_fevals")
      call check_close(res%f, prob%f(res%x), 0._pr, "PRIMA res%f is f(res%x)")
   end subroutine limits

   subroutine praxis_checks()
      type(Rosenbrock) :: rosen
      type(Beale) :: bea
      type(Sphere) :: sph
      type(Stopper) :: stp
      type(PraxisOuter) :: pout
      type(Praxis) :: opt
      type(OptimizeResult) :: res, res2
      real(pr) :: x5(5), x1(1), x3(3), a(1), x2(2)
      integer :: seed, n_ok

      rosen%analytic = .false.
      x2 = [-1.2_pr, 1._pr]
      call minimize(rosen, x2, res, opt)
      call check(res%success, "Praxis Rosenbrock converged")
      call check_close(x2, [1._pr, 1._pr], 1e-6_pr, "Praxis Rosenbrock")
      ! Brent's code takes 189 evaluations (this port matches it exactly
      ! without optimization); rounding under -O3 changes the count a little
      call check(abs(res%n_fevals - 189) <= 40, "Praxis Rosenbrock evaluations close to Brent's code")

      ! From (1, 1) the random steps of PRAXIS can send it into the
      ! asymptotic valley of Beale (y -> 1, x -> -inf); from (2, 0.2) it
      ! finds the minimum for every seed
      n_ok = 0
      do seed = 1, 10
         opt%seed = seed
         x2 = [2._pr, 0.2_pr]
         call minimize(bea, x2, res, opt)
         if (res%success .and. all(abs(x2 - [3._pr, 0.5_pr]) < 1e-6_pr)) n_ok = n_ok + 1
      end do
      call check(n_ok == 10, "Praxis Beale for every seed")
      opt%seed = 42

      x5 = [-1.2_pr, 1._pr, -1.2_pr, 1._pr, -1.2_pr]
      opt%xtol = 1e-10_pr
      call minimize(rosen, x5, res, opt)
      call check(res%success, "Praxis 5-D Rosenbrock converged")
      call check_close(x5, [1._pr, 1._pr, 1._pr, 1._pr, 1._pr], 1e-6_pr, "Praxis 5-D Rosenbrock")
      call check_close(res%f, rosen%f(res%x), 0._pr, "Praxis res%f is f(res%x)")
      call check(abs(res%n_fevals - 577) <= 120, "Praxis 5-D Rosenbrock evaluations close to Brent's code")

      x1 = [3._pr]
      call minimize(sph, x1, res, opt)
      call check(res%success, "Praxis 1-D converged")
      call check_close(x1(1), 0._pr, 1e-8_pr, "Praxis 1-D")

      sph%lb = [-1._pr]
      sph%ub = [1._pr]
      call minimize(sph, x1, res, opt)
      call check(res%status == STATUS_INVALID_INPUT, "Praxis rejects bounds")

      stp%stop_at = 2
      x3 = [1._pr, 2._pr, 3._pr]
      call minimize(stp, x3, res, opt)
      call check(res%status == STATUS_STOPPED_BY_USER, "Praxis monitor stops")
      call check(res%n_iter == 2, "Praxis stops at the requested iteration")

      stp%stop_at = huge(1)
      opt%max_iter = 1
      x3 = [1._pr, 2._pr, 3._pr]
      call minimize(stp, x3, res, opt)
      call check(res%status == STATUS_MAX_ITER, "Praxis honours max_iter")

      opt%max_iter = 10000
      opt%max_fevals = 10
      x3 = [1._pr, 2._pr, 3._pr]
      call minimize(stp, x3, res, opt)
      call check(res%status == STATUS_MAX_FEVALS, "Praxis honours max_fevals")
      call check(res%n_fevals <= 10, "Praxis does not overshoot max_fevals")
      call check_close(res%f, stp%f(res%x), 0._pr, "Praxis res%f is f(res%x) at the budget")

      opt%max_fevals = huge(1)
      x5 = [-1.2_pr, 1._pr, -1.2_pr, 1._pr, -1.2_pr]
      opt%ill_conditioned = .true.
      opt%scaling = 10
      call minimize(rosen, x5, res, opt)
      x5 = [-1.2_pr, 1._pr, -1.2_pr, 1._pr, -1.2_pr]
      call minimize(rosen, x5, res2, opt)
      call check(res%success, "Praxis with random steps and scaling converged")
      call check_close(x5, [1._pr, 1._pr, 1._pr, 1._pr, 1._pr], 1e-6_pr, &
         "Praxis with random steps and scaling")
      call check(res%n_fevals == res2%n_fevals, "Praxis is reproducible")

      a = 0
      call minimize(pout, a, res, opt)
      call check(res%success, "nested Praxis converges")
      call check_close(a(1), 7._pr / 3._pr, 1e-5_pr, "nested Praxis solution")
   end subroutine praxis_checks

   subroutine nested()
      type(Outer) :: prob
      type(NelderMead) :: nm
      type(OptimizeResult) :: res
      real(pr) :: a(1)
      a = 0
      nm%ftol = 1e-10_pr
      call minimize(prob, a, res, nm)
      call check(res%success, "nested BOBYQA converges")
      call check_close(a(1), 7._pr / 3._pr, 1e-4_pr, "nested BOBYQA solution")
   end subroutine nested
end program test_derivative_free
