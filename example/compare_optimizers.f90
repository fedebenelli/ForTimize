!! Solve the same problem with every unconstrained optimizer.
!!
!! Switching algorithms only changes the optimizer object passed to
!! `minimize`; the problem definition stays the same.
module extended_rosenbrock
   use ForTimize, only: pr, Problem
   implicit none

   type, extends(Problem) :: Rosenbrock
      !! n-dimensional Rosenbrock function, minimum at x = (1, ..., 1).
   contains
      procedure :: f
      procedure :: grad
      procedure :: has_gradient
   end type Rosenbrock

contains

   function f(self, x) result(fx)
      class(Rosenbrock), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      integer :: n
      n = size(x)
      fx = sum((1 - x(:n - 1))**2 + 100 * (x(2:) - x(:n - 1)**2)**2)
   end function f

   subroutine grad(self, x, g)
      class(Rosenbrock), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      integer :: n
      n = size(x)
      g = 0
      g(:n - 1) = -2 * (1 - x(:n - 1)) - 400 * x(:n - 1) * (x(2:) - x(:n - 1)**2)
      g(2:) = g(2:) + 200 * (x(2:) - x(:n - 1)**2)
   end subroutine grad

   logical function has_gradient(self)
      class(Rosenbrock), intent(in) :: self
      has_gradient = .true.
   end function has_gradient
end module extended_rosenbrock

program compare_optimizers
   use ForTimize, only: pr, minimize, Optimizer, OptimizeResult, &
      NelderMead, GradientDescent, BFGS, LBFGS
   use extended_rosenbrock, only: Rosenbrock
   implicit none

   type(Rosenbrock) :: prob
   type(NelderMead) :: nm
   type(GradientDescent) :: gd
   type(BFGS) :: bfgs_
   type(LBFGS) :: lbfgs_

   gd%max_iter = 100000

   print '(a16, a8, a10, a10, a10, a14)', &
      "optimizer", "success", "n_iter", "n_fevals", "n_gevals", "|x - x*|"
   call run(nm)
   call run(gd)
   call run(bfgs_)
   call run(lbfgs_)

contains

   subroutine run(opt)
      class(Optimizer), intent(in out) :: opt
      type(OptimizeResult) :: res
      real(pr) :: x(4)

      x = [-1.2_pr, 1._pr, -1.2_pr, 1._pr]
      call minimize(prob, x, res, opt)
      print '(a16, l8, 3i10, es14.4)', res%solver, res%success, &
         res%n_iter, res%n_fevals, res%n_gevals, norm2(x - 1)
   end subroutine run
end program compare_optimizers
