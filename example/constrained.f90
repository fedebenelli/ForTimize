!! Hock-Schittkowski problem 71, a classic constrained test problem:
!!
!!    min   x1 x4 (x1 + x2 + x3) + x3
!!    s.t.  x1 x2 x3 x4 >= 25
!!          x1^2 + x2^2 + x3^2 + x4^2 = 40
!!          1 <= x <= 5
!!
!! Constraints are written as h(x) = 0 and g(x) <= 0. Derivatives are not
!! given, so they are computed by finite differences.
module hs071_problem
   use ForTimize, only: pr, ConstrainedProblem
   implicit none

   type, extends(ConstrainedProblem) :: HS071
   contains
      procedure :: f
      procedure :: eq
      procedure :: ineq
   end type HS071

contains

   function f(self, x) result(fx)
      class(HS071), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = x(1) * x(4) * (x(1) + x(2) + x(3)) + x(3)
   end function f

   subroutine eq(self, x, h)
      class(HS071), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: h(:)
      h(1) = sum(x**2) - 40
   end subroutine eq

   subroutine ineq(self, x, g)
      class(HS071), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      g(1) = 25 - product(x)
   end subroutine ineq
end module hs071_problem

program constrained
   use ForTimize, only: pr, minimize, OptimizeResult
   use hs071_problem, only: HS071
   implicit none

   type(HS071) :: prob
   type(OptimizeResult) :: res
   real(pr) :: x(4)

   prob%n_eq = 1
   prob%n_ineq = 1
   prob%lb = [1, 1, 1, 1]
   prob%ub = [5, 5, 5, 5]

   x = [1._pr, 5._pr, 5._pr, 1._pr]
   call minimize(prob, x, res) ! SLSQP is chosen for constrained problems
   call res%print()
   print '(a)', "expected: f = 17.0140173 at x = (1, 4.7429994, 3.8211503, 1.3794082)"
end program constrained
