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
   !! SLSQP on constrained problems.
   use ForTimize, only: pr, OptimizeResult, SLSQP, minimize, &
      STATUS_STOPPED_BY_USER
   use test_problems, only: HS071, hs071_problem, hs071_fopt, hs071_xopt, &
      Sphere
   use constrained_fixtures, only: Circle, HalfPlane
   use testing, only: check, check_close, finish
   implicit none

   call hock_schittkowski_71()
   call simple()
   call bounds_only()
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
end program test_constrained
