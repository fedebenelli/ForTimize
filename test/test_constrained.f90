module constrained_fixtures
   use ForTimize, only: pr, ConstrainedProblem
   implicit none

   type, extends(ConstrainedProblem) :: Circle
      !! min x1 + x2 s.t. x1^2 + x2^2 = 2, solution (-1, -1)
   contains
      procedure :: f => circle_f
      procedure :: eq => circle_eq
   end type Circle

   type, extends(ConstrainedProblem) :: HalfPlane
      !! min (x1 - 2)^2 + (x2 - 1)^2 s.t. x1 + x2 <= 2, solution (1.5, 0.5)
      integer :: calls = 0
      integer :: stop_at = huge(1)
   contains
      procedure :: f => half_f
      procedure :: ineq => half_ineq
      procedure :: monitor => half_monitor
   end type HalfPlane

   type, extends(ConstrainedProblem) :: BigBall
      !! min sum((x - 1)^2) s.t. sum(x) = 0 and sum(x^2) <= n / 4, with
      !! analytic derivatives. Solution x = 0 (the minimizer on the
      !! hyperplane, inside the ball), f = n.
   contains
      procedure :: f => big_f
      procedure :: grad => big_grad
      procedure :: has_gradient => big_has_gradient
      procedure :: eq => big_eq
      procedure :: ineq => big_ineq
      procedure :: eq_jac => big_eq_jac
      procedure :: ineq_jac => big_ineq_jac
      procedure :: has_constraint_jacobians => big_has_gradient
   end type BigBall

contains

   function big_f(self, x) result(fx)
      class(BigBall), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = sum((x - 1)**2)
   end function big_f

   subroutine big_grad(self, x, g)
      class(BigBall), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      g = 2 * (x - 1)
   end subroutine big_grad

   logical function big_has_gradient(self)
      class(BigBall), intent(in) :: self
      big_has_gradient = .true.
   end function big_has_gradient

   subroutine big_eq(self, x, h)
      class(BigBall), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: h(:)
      h(1) = sum(x)
   end subroutine big_eq

   subroutine big_ineq(self, x, g)
      class(BigBall), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      g(1) = sum(x**2) - size(x) / 4._pr
   end subroutine big_ineq

   subroutine big_eq_jac(self, x, jac)
      class(BigBall), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: jac(:, :)
      jac(1, :) = 1
   end subroutine big_eq_jac

   subroutine big_ineq_jac(self, x, jac)
      class(BigBall), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: jac(:, :)
      jac(1, :) = 2 * x
   end subroutine big_ineq_jac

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

   function half_f(self, x) result(fx)
      class(HalfPlane), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = (x(1) - 2)**2 + (x(2) - 1)**2
   end function half_f

   subroutine half_ineq(self, x, g)
      class(HalfPlane), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      g(1) = x(1) + x(2) - 2
   end subroutine half_ineq

   logical function half_monitor(self, iter, x, fx) result(stop)
      class(HalfPlane), intent(in out) :: self
      integer, intent(in) :: iter
      real(pr), intent(in) :: x(:)
      real(pr), intent(in) :: fx
      stop = iter >= self%stop_at
   end function half_monitor
end module constrained_fixtures

program test_constrained
   !! SLSQP and AugmentedLagrangian on constrained problems.
   use ForTimize, only: pr, OptimizeResult, SLSQP, AugmentedLagrangian, BOBYQA, minimize, &
      STATUS_STOPPED_BY_USER
   use test_problems, only: HS071, hs071_problem, hs071_fopt, hs071_xopt, &
      Sphere
   use constrained_fixtures, only: Circle, HalfPlane, BigBall
   use testing, only: check, check_close, finish
   implicit none

   call hock_schittkowski_71()
   call simple()
   call bounds_only()
   call augmented_lagrangian()
   call finish()

contains

   subroutine hock_schittkowski_71()
      type(HS071) :: prob
      type(SLSQP) :: opt
      type(OptimizeResult) :: res
      real(pr) :: x(4), h(1), g(1)

      prob = hs071_problem()
      x = [1._pr, 5._pr, 5._pr, 1._pr]
      call minimize(prob, x, res, opt)
      call check(res%success, "SLSQP HS071 converged")
      call check_close(res%f, hs071_fopt, 1e-5_pr, "SLSQP HS071 objective")
      call check_close(x, hs071_xopt, 1e-4_pr, "SLSQP HS071 solution")
      call prob%eq(x, h)
      call prob%ineq(x, g)
      call check(abs(h(1)) < 1e-6_pr .and. g(1) < 1e-6_pr, "SLSQP HS071 feasible")

      x = [1._pr, 5._pr, 5._pr, 1._pr]
      call minimize(prob, x, res)
      call check(res%solver == "SLSQP", "default constrained optimizer is SLSQP")
   end subroutine hock_schittkowski_71

   subroutine simple()
      type(Circle) :: circ
      type(HalfPlane) :: half
      type(SLSQP) :: opt
      type(OptimizeResult) :: res
      real(pr) :: x(2)

      circ%n_eq = 1
      x = [-0.5_pr, -1.5_pr]
      call minimize(circ, x, res, opt)
      call check(res%success, "SLSQP circle converged")
      call check_close(x, [-1._pr, -1._pr], 1e-6_pr, "SLSQP equality constraint")

      half%n_ineq = 1
      x = 0
      call minimize(half, x, res, opt)
      call check(res%success, "SLSQP half plane converged")
      call check_close(x, [1.5_pr, 0.5_pr], 1e-6_pr, "SLSQP inequality constraint")

      half%stop_at = 2
      x = 0
      call minimize(half, x, res, opt)
      call check(res%status == STATUS_STOPPED_BY_USER, "SLSQP monitor stops")
   end subroutine simple

   subroutine bounds_only()
      type(Sphere) :: sph
      type(SLSQP) :: opt
      type(OptimizeResult) :: res
      real(pr) :: x(2)

      sph%lb = [1._pr, -1._pr]
      sph%ub = [2._pr, 1._pr]
      x = [1.5_pr, 0.5_pr]
      call minimize(sph, x, res, opt)
      call check(res%success, "SLSQP bounds only converged")
      call check_close(x, [1._pr, 0._pr], 1e-6_pr, "SLSQP bounds only")
   end subroutine bounds_only

   subroutine augmented_lagrangian()
      type(AugmentedLagrangian) :: opt
      type(HS071) :: prob
      type(Circle) :: circ
      type(HalfPlane) :: half
      type(BigBall) :: big
      type(OptimizeResult) :: res
      real(pr) :: x4(4), x(2), h(1), g(1)
      real(pr), allocatable :: xb(:)

      prob = hs071_problem()
      x4 = [1._pr, 5._pr, 5._pr, 1._pr]
      call minimize(prob, x4, res, opt)
      call check(res%success, "AugmentedLagrangian HS071 converged")
      call check_close(res%f, hs071_fopt, 1e-5_pr, "AugmentedLagrangian HS071 objective")
      call check_close(x4, hs071_xopt, 1e-4_pr, "AugmentedLagrangian HS071 solution")
      call check_close(res%f, prob%f(res%x), 0._pr, "AugmentedLagrangian res%f is f(res%x)")
      call prob%eq(x4, h)
      call prob%ineq(x4, g)
      call check(abs(h(1)) < 1e-7_pr .and. g(1) < 1e-7_pr, "AugmentedLagrangian HS071 feasible")

      circ%n_eq = 1
      x = [-0.5_pr, -1.5_pr]
      call minimize(circ, x, res, opt)
      call check(res%success, "AugmentedLagrangian circle converged")
      call check_close(x, [-1._pr, -1._pr], 1e-6_pr, "AugmentedLagrangian equality constraint")

      half%n_ineq = 1
      x = 0
      call minimize(half, x, res, opt)
      call check(res%success, "AugmentedLagrangian half plane converged")
      call check_close(x, [1.5_pr, 0.5_pr], 1e-6_pr, "AugmentedLagrangian inequality constraint")

      half%stop_at = 2
      x = 0
      call minimize(half, x, res, opt)
      call check(res%status == STATUS_STOPPED_BY_USER, "AugmentedLagrangian monitor stops")
      call check(res%n_iter == 2, "AugmentedLagrangian stops at the requested iteration")

      big%n_eq = 1
      big%n_ineq = 1
      allocate (xb(500))
      xb = 0.01_pr
      xb(1) = 1
      call minimize(big, xb, res, opt)
      call check(res%success, "AugmentedLagrangian 500 variables converged")
      call check(maxval(abs(xb)) < 1e-6_pr, "AugmentedLagrangian 500 variables")

      allocate (BOBYQA :: opt%local)
      opt%local%xtol = 1e-10_pr
      x = [-0.5_pr, -1.5_pr]
      call minimize(circ, x, res, opt)
      call check(res%success, "AugmentedLagrangian(BOBYQA) converged")
      call check(res%solver == "AugmentedLagrangian(BOBYQA)", "AugmentedLagrangian solver name")
      call check_close(x, [-1._pr, -1._pr], 1e-5_pr, "AugmentedLagrangian(BOBYQA) circle")
      call check(res%n_gevals == 0, "AugmentedLagrangian(BOBYQA) uses no gradients")
   end subroutine augmented_lagrangian
end program test_constrained
