module minimize_fixtures
   use ForTimize, only: pr, Problem, OptimizeResult, NelderMead, minimize
   implicit none

   type, extends(Problem) :: Counted
      !! Sphere that counts its own evaluations and can stop after
      !! `stop_at` iterations.
      integer :: calls = 0
      integer :: stop_at = huge(1)
      integer :: last_iter = 0
   contains
      procedure :: f => counted_f
      procedure :: monitor => counted_monitor
   end type Counted

   type, extends(Problem) :: Inner
      !! g(y) = (y - a)^2 + (y - 1)^2, minimum (a - 1)^2 / 2 at y = (a + 1)/2
      real(pr) :: a = 0
   contains
      procedure :: f => inner_f
   end type Inner

   type, extends(Problem) :: Outer
      !! F(a) = min_y g(y; a) + (a - 3)^2, minimum at a = 7/3.
      !! Each evaluation runs a nested optimization.
   contains
      procedure :: f => outer_f
   end type Outer

contains

   function counted_f(self, x) result(fx)
      class(Counted), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      self%calls = self%calls + 1
      fx = sum(x**2)
   end function counted_f

   logical function counted_monitor(self, iter, x, fx) result(stop)
      class(Counted), intent(in out) :: self
      integer, intent(in) :: iter
      real(pr), intent(in) :: x(:)
      real(pr), intent(in) :: fx
      self%last_iter = iter
      stop = iter >= self%stop_at
   end function counted_monitor

   function inner_f(self, x) result(fx)
      class(Inner), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = (x(1) - self%a)**2 + (x(1) - 1)**2
   end function inner_f

   function outer_f(self, x) result(fx)
      class(Outer), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      type(Inner) :: in
      type(NelderMead) :: nm
      type(OptimizeResult) :: res
      real(pr) :: y(1)
      in%a = x(1)
      y = 0
      nm%ftol = 1e-12_pr
      call minimize(in, y, res, nm)
      fx = res%f + (x(1) - 3)**2
   end function outer_f
end module minimize_fixtures

program test_minimize
   !! The generic machinery: default optimizer, validation, counting,
   !! user monitor and reentrancy.
   use ForTimize, only: pr, OptimizeResult, NelderMead, GradientDescent, &
      minimize, STATUS_INVALID_INPUT, STATUS_STOPPED_BY_USER, STATUS_MAX_FEVALS
   use test_problems, only: Rosenbrock, HS071, hs071_problem, Rastrigin, &
      rastrigin_problem
   use minimize_fixtures, only: Counted, Outer
   use testing, only: check, check_close, finish
   implicit none

   call default_optimizer()
   call validation()
   call counting_and_limits()
   call reentrancy()
   call finish()

contains

   subroutine default_optimizer()
      type(Rosenbrock) :: prob
      type(OptimizeResult) :: res
      real(pr) :: x(2)
      x = [-1.2_pr, 1._pr]
      call minimize(prob, x, res)
      call check(res%success, "default optimizer converges")
      call check(res%solver == "LBFGS", "default optimizer with gradient is LBFGS")
      call check_close(x, [1._pr, 1._pr], 1e-3_pr, "default optimizer solution")

      prob%analytic = .false.
      x = [-1.2_pr, 1._pr]
      call minimize(prob, x, res)
      call check(res%success, "default derivative-free optimizer converges")
      call check(res%solver == "NelderMead", "default small derivative-free optimizer is NelderMead")
   end subroutine default_optimizer

   subroutine validation()
      type(Rastrigin) :: bounded
      type(HS071) :: constrained
      type(Rosenbrock) :: rosen
      type(NelderMead) :: nm
      type(OptimizeResult) :: res
      real(pr) :: x(2), x4(4)

      bounded = rastrigin_problem(2)
      x = [1._pr, 1._pr]
      call minimize(bounded, x, res, nm)
      call check(res%status == STATUS_INVALID_INPUT, "bounds rejected by NelderMead")
      call check(index(res%message, "bounds") > 0, "message mentions bounds")
      call check_close(x, [1._pr, 1._pr], 0._pr, "x untouched on invalid input")

      constrained = hs071_problem()
      deallocate (constrained%lb, constrained%ub)
      x4 = 2
      call minimize(constrained, x4, res, nm)
      call check(res%status == STATUS_INVALID_INPUT, "constraints rejected by NelderMead")

      rosen%lb = [0._pr, 0._pr, 0._pr]
      rosen%ub = [1._pr, 1._pr, 1._pr]
      call minimize(rosen, x, res)
      call check(res%status == STATUS_INVALID_INPUT, "bounds of the wrong size are rejected")

      nm%step = [1._pr]
      deallocate (rosen%lb, rosen%ub)
      call minimize(rosen, x, res, nm)
      call check(res%status == STATUS_INVALID_INPUT, "NelderMead rejects wrong step size")
   end subroutine validation

   subroutine counting_and_limits()
      type(Counted) :: prob
      type(NelderMead) :: nm
      type(GradientDescent) :: gd
      type(OptimizeResult) :: res
      real(pr) :: x(3)

      x = [1._pr, 2._pr, 3._pr]
      call minimize(prob, x, res, nm)
      call check(res%n_fevals == prob%calls, "NelderMead counts every evaluation")
      call check(res%n_iter == prob%last_iter, "monitor called every iteration")

      prob = Counted(stop_at=5)
      x = [1._pr, 2._pr, 3._pr]
      call minimize(prob, x, res, nm)
      call check(res%status == STATUS_STOPPED_BY_USER, "monitor stops NelderMead")
      call check(res%n_iter == 5, "stopped at the requested iteration")

      prob = Counted()
      nm%max_fevals = 20
      x = [1._pr, 2._pr, 3._pr]
      call minimize(prob, x, res, nm)
      call check(res%status == STATUS_MAX_FEVALS, "NelderMead honours max_fevals")
      call check(res%n_fevals <= 20 + 2 * size(x) + 2, "max_fevals is not overshot much")
      call check_close(res%f, prob%f(res%x), 0._pr, "res%f is f(res%x)")

      ! FD gradient: each gradient counts as one gradient evaluation, the
      ! objective calls it makes are not counted as objective evaluations
      prob = Counted()
      gd%max_iter = 3
      x = [1._pr, 2._pr, 3._pr]
      call minimize(prob, x, res, gd)
      call check(res%n_gevals >= res%n_iter, "GD counts FD gradient evaluations")
      call check(prob%calls > res%n_fevals, "FD calls are not objective evaluations")
   end subroutine counting_and_limits

   subroutine reentrancy()
      type(Outer) :: prob
      type(NelderMead) :: nm
      type(OptimizeResult) :: res
      real(pr) :: a(1)
      a = 0
      nm%ftol = 1e-10_pr
      call minimize(prob, a, res, nm)
      call check(res%success, "nested optimization converges")
      call check_close(a(1), 7._pr / 3._pr, 1e-4_pr, "nested optimization solution")
   end subroutine reentrancy
end program test_minimize
