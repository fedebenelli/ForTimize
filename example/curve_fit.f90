!! Fit the parameters of a quadratic model to a set of data points.
!!
!! The data live inside the problem type, so the objective accesses them
!! type-safely as `self%t` and `self%y`. The problem is solved as a
!! `LeastSquaresProblem` (only the residuals are written; the objective
!! \( \frac{1}{2}\|r\|^2 \) and its gradient are derived), first with the
!! default least-squares optimizer and then with Nelder-Mead.
module quadratic_fit
   use ForTimize, only: pr, LeastSquaresProblem
   implicit none

   type, extends(LeastSquaresProblem) :: QuadraticFit
      real(pr), allocatable :: t(:) !! Independent variable
      real(pr), allocatable :: y(:) !! Measurements
   contains
      procedure :: residuals
      procedure :: jacobian
      procedure :: has_jacobian
   end type QuadraticFit

contains

   subroutine residuals(self, x, r)
      !! r_i = a t_i^2 + b t_i + c - y_i, with x = [a, b, c]
      class(QuadraticFit), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: r(:)
      r = x(1) * self%t**2 + x(2) * self%t + x(3) - self%y
   end subroutine residuals

   subroutine jacobian(self, x, jac)
      !! Analytic Jacobian of the residuals (optional: without it finite
      !! differences are used).
      class(QuadraticFit), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: jac(:, :)
      jac(:, 1) = self%t**2
      jac(:, 2) = self%t
      jac(:, 3) = 1
   end subroutine jacobian

   logical function has_jacobian(self)
      class(QuadraticFit), intent(in) :: self
      has_jacobian = .true.
   end function has_jacobian
end module quadratic_fit

program curve_fit
   use ForTimize, only: pr, minimize, OptimizeResult, NelderMead
   use quadratic_fit, only: QuadraticFit
   implicit none

   type(QuadraticFit) :: fit
   type(NelderMead) :: nm
   type(OptimizeResult) :: res
   real(pr) :: x(3)

   fit%t = [1.3_pr, 2.6_pr, 3.3_pr, 4.1_pr]
   fit%y = [2.3_pr, 5.6_pr, 9.3_pr, 15.1_pr]
   fit%m = size(fit%t)

   print *, "Default optimizer for least squares (Levenberg-Marquardt)"
   x = [1._pr, 1._pr, 1._pr]
   call minimize(fit, x, res)
   call res%print()

   print *
   print *, "Nelder-Mead on the same problem (uses only f = ||r||^2 / 2)"
   x = [1._pr, 1._pr, 1._pr]
   nm%ftol = 1e-12_pr
   call minimize(fit, x, res, nm)
   call res%print()
end program curve_fit
