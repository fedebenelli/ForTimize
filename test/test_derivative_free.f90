module derivative_free_fixtures
   use ForTimize, only: pr, Problem, ConstrainedProblem, OptimizeResult, &
      BOBYQA, minimize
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
      COBYLA, NelderMead, minimize, STATUS_STOPPED_BY_USER, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS
   use test_problems, only: Rosenbrock, Beale, Sphere, HS071, hs071_problem, &
      hs071_fopt, hs071_xopt
   use derivative_free_fixtures, only: Circle, Outer, Stopper
   use testing, only: check, check_close, finish
   implicit none

   type(BOBYQA) :: bob
   type(NEWUOA) :: newu
   type(UOBYQA) :: uob
   type(COBYLA) :: cob

   call unconstrained(bob, "BOBYQA")
   call unconstrained(newu, "NEWUOA")
   call unconstrained(uob, "UOBYQA")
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
