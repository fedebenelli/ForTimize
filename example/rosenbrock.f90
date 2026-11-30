!! Minimize the Rosenbrock function.
!!
!! Shows the basic workflow: extend `Problem`, implement `f` (and optionally
!! the gradient), call `minimize`, and inspect the `OptimizeResult`.
!! It also uses `monitor` to print the progress every 20 iterations.
module rosenbrock_problem
   use ForTimize, only: pr, Problem
   implicit none

   type, extends(Problem) :: Rosenbrock
      real(pr) :: a = 1 !! Parameters of the function, minimum at (a, a**2)
      real(pr) :: b = 100
   contains
      procedure :: f
      procedure :: grad
      procedure :: has_gradient
      procedure :: monitor
   end type Rosenbrock

contains

   function f(self, x) result(fx)
      class(Rosenbrock), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = (self%a - x(1))**2 + self%b * (x(2) - x(1)**2)**2
   end function f

   subroutine grad(self, x, g)
      class(Rosenbrock), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      g(1) = -2 * (self%a - x(1)) - 4 * self%b * x(1) * (x(2) - x(1)**2)
      g(2) = 2 * self%b * (x(2) - x(1)**2)
   end subroutine grad

   logical function has_gradient(self)
      class(Rosenbrock), intent(in) :: self
      has_gradient = .true.
   end function has_gradient

   logical function monitor(self, iter, x, fx) result(stop)
      class(Rosenbrock), intent(in out) :: self
      integer, intent(in) :: iter
      real(pr), intent(in) :: x(:)
      real(pr), intent(in) :: fx
      if (mod(iter, 20) == 0) print '(i6, 3es14.5)', iter, x, fx
      stop = .false.
   end function monitor
end module rosenbrock_problem

program rosenbrock_example
   use ForTimize, only: pr, minimize, OptimizeResult
   use rosenbrock_problem, only: Rosenbrock
   implicit none

   type(Rosenbrock) :: prob
   type(OptimizeResult) :: res
   real(pr) :: x(2)

   x = [-1.2_pr, 1._pr]
   call minimize(prob, x, res) ! default optimizer
   call res%print()
end program rosenbrock_example
