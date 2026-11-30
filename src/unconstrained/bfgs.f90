module ForTimize__unconstrained_bfgs
   !! BFGS quasi-Newton method with a strong Wolfe line search.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_LINE_SEARCH_FAILED
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use ForTimize__unconstrained_line_search, only: strong_wolfe
   implicit none
   private

   public :: BFGS, qn_converged

   type, extends(Optimizer) :: BFGS
      !! BFGS quasi-Newton method. Keeps a dense \( n \times n \)
      !! approximation of the inverse Hessian, so it suits small and
      !! medium problems. For large ones use `LBFGS`.
      !!
      !! Converges when \( \|\nabla f\|_\infty \le \) `gtol`, or when both
      !! the change of `f` and the step are small relative to `ftol` and
      !! `xtol`.
      !!
      !! Reference: Nocedal & Wright, Numerical Optimization, Algorithm 6.1.
      real(pr) :: c1 = 1e-4_pr !! Sufficient decrease parameter
      real(pr) :: c2 = 0.9_pr !! Curvature parameter
   contains
      procedure :: solve => bfgs_solve
      procedure :: capabilities => bfgs_capabilities
      procedure :: name => bfgs_name
   end type BFGS

contains

   function bfgs_name(self) result(name)
      class(BFGS), intent(in) :: self
      character(len=:), allocatable :: name
      name = "BFGS"
   end function bfgs_name

   function bfgs_capabilities(self) result(caps)
      class(BFGS), intent(in) :: self
      type(Capabilities) :: caps
      caps%uses_gradient = .true.
   end function bfgs_capabilities

   pure logical function qn_converged(self, f, f_new, x, x_new)
      !! Shared convergence test on the change of `f` and `x`.
      class(Optimizer), intent(in) :: self
      real(pr), intent(in) :: f, f_new, x(:), x_new(:)
      qn_converged = abs(f - f_new) <= self%ftol * (1 + abs(f)) &
         .and. norm2(x_new - x) <= self%xtol * (1 + norm2(x))
   end function qn_converged

   recursive subroutine bfgs_solve(self, ev, x, res)
      class(BFGS), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      real(pr) :: f, f_new, alpha, sy, rho, yhy
      real(pr), dimension(size(x)) :: g, g_new, x_new, d, s, y, hy
      real(pr) :: h(size(x), size(x))
      logical :: ok, fresh
      integer :: n, i, iter

      n = size(x)
      call identity(h)
      fresh = .true. ! h has not been updated since the last reset

      call ev%fg(x, f, g)
      res%status = STATUS_MAX_ITER

      do iter = 1, self%max_iter
         res%n_iter = iter

         if (maxval(abs(g)) <= self%gtol) then
            res%status = STATUS_CONVERGED
            exit
         end if

         if (ev%report(iter, x, f)) then
            res%status = STATUS_STOPPED_BY_USER
            exit
         end if

         d = -matmul(h, g)
         if (.not. dot_product(g, d) < 0) then
            call identity(h)
            fresh = .true.
            d = -g
         end if

         alpha = 1
         if (fresh) alpha = min(1._pr, 1 / norm2(g))

         call strong_wolfe(ev, x, f, g, d, alpha, self%c1, self%c2, &
            x_new, f_new, g_new, ok)

         if (.not. ok) then
            if (ev%exhausted()) then
               res%status = STATUS_MAX_FEVALS
               exit
            else if (.not. fresh) then
               ! Retry along the steepest descent direction
               call identity(h)
               fresh = .true.
               cycle
            end if
            res%status = STATUS_LINE_SEARCH_FAILED
            exit
         end if

         s = x_new - x
         y = g_new - g

         if (qn_converged(self, f, f_new, x, x_new)) then
            x = x_new; f = f_new; g = g_new
            res%status = STATUS_CONVERGED
            exit
         end if

         sy = dot_product(s, y)
         if (sy > sqrt(epsilon(1._pr)) * norm2(s) * norm2(y)) then
            if (fresh) then
               ! Scale the initial matrix (Nocedal & Wright eq. 6.20)
               call identity(h)
               h = h * sy / dot_product(y, y)
            end if
            rho = 1 / sy
            hy = matmul(h, y)
            yhy = dot_product(y, hy)
            do i = 1, n
               h(:, i) = h(:, i) - rho * (s * hy(i) + hy * s(i)) &
                  + (rho**2 * yhy + rho) * s * s(i)
            end do
            fresh = .false.
         end if

         x = x_new; f = f_new; g = g_new

         if (ev%exhausted()) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if
      end do

      res%f = f
      res%grad = g
   end subroutine bfgs_solve

   pure subroutine identity(a)
      real(pr), intent(out) :: a(:, :)
      integer :: i
      a = 0
      do i = 1, size(a, 1)
         a(i, i) = 1
      end do
   end subroutine identity
end module ForTimize__unconstrained_bfgs
