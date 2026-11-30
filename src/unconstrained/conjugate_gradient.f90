module ForTimize__unconstrained_conjugate_gradient
   !! Nonlinear conjugate gradient methods.
   !!
   !! References:
   !!
   !! - W. W. Hager and H. Zhang, A new conjugate gradient method with
   !!   guaranteed descent and an efficient line search, SIAM Journal on
   !!   Optimization 16 (2005) 170-192.
   !! - J. Nocedal and S. J. Wright, Numerical Optimization, 2nd ed.,
   !!   Springer (2006), section 5.2.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_LINE_SEARCH_FAILED, &
      STATUS_INVALID_INPUT
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use ForTimize__unconstrained_line_search, only: strong_wolfe
   use ForTimize__unconstrained_bfgs, only: qn_converged
   implicit none
   private

   public :: ConjugateGradient

   type, extends(Optimizer) :: ConjugateGradient
      !! Nonlinear conjugate gradient: \( d_{k+1} = -g_{k+1} + \beta_k d_k \),
      !! with a strong Wolfe line search. It stores only a few vectors, so it
      !! suits very large problems with cheap gradients.
      !!
      !! `variant` chooses \(\beta_k\):
      !!
      !! - `"HZ"` (default): Hager and Zhang (CG_DESCENT), with their lower
      !!   bound that guarantees descent;
      !! - `"PR+"`: Polak-Ribière, truncated at zero;
      !! - `"FR"`: Fletcher-Reeves.
      !!
      !! The direction is reset to steepest descent every `restart`
      !! iterations (0 means `n`) and whenever it is not of descent.
      !! Converges like `BFGS`.
      character(len=8) :: variant = "HZ"
      integer :: restart = 0
      real(pr) :: c1 = 1e-4_pr !! Sufficient decrease parameter
      real(pr) :: c2 = 0.1_pr !! Curvature parameter (CG needs an accurate line search)
      real(pr) :: eta = 0.01_pr !! Hager-Zhang lower bound parameter
   contains
      procedure :: solve => cg_solve
      procedure :: capabilities => cg_capabilities
      procedure :: name => cg_name
   end type ConjugateGradient

contains

   function cg_name(self) result(name)
      class(ConjugateGradient), intent(in) :: self
      character(len=:), allocatable :: name
      name = "ConjugateGradient(" // trim(self%variant) // ")"
   end function cg_name

   function cg_capabilities(self) result(caps)
      class(ConjugateGradient), intent(in) :: self
      type(Capabilities) :: caps
      caps%uses_gradient = .true.
   end function cg_capabilities

   recursive subroutine cg_solve(self, ev, x, res)
      class(ConjugateGradient), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      real(pr), dimension(size(x)) :: g, g_new, x_new, d, y
      real(pr) :: f, f_new, alpha, gd, gd_prev, beta, dy, eta_k
      integer :: n, iter, since_restart, period, kind
      logical :: ok, fresh

      select case (trim(self%variant))
       case ("HZ")
         kind = 1
       case ("PR+")
         kind = 2
       case ("FR")
         kind = 3
       case default
         res%status = STATUS_INVALID_INPUT
         res%message = "ConjugateGradient: unknown variant '" // trim(self%variant) // "'"
         return
      end select

      n = size(x)
      period = self%restart
      if (period <= 0) period = n

      call ev%fg(x, f, g)
      d = -g
      fresh = .true.
      since_restart = 0
      gd_prev = 0
      alpha = 1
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

         gd = dot_product(g, d)
         if (.not. gd < 0) then
            d = -g
            gd = -dot_product(g, g)
            fresh = .true.
         end if

         ! Initial step: unit-length first step, then the step that gives
         ! the same first-order change as the previous one
         if (fresh) then
            alpha = min(1._pr, 1 / norm2(g))
         else
            alpha = alpha * gd_prev / gd
            if (.not. alpha > 0) alpha = 1
         end if

         call strong_wolfe(ev, x, f, g, d, alpha, self%c1, self%c2, &
            x_new, f_new, g_new, ok)
         if (.not. ok) then
            if (ev%exhausted()) then
               res%status = STATUS_MAX_FEVALS
               exit
            else if (.not. fresh) then
               d = -g
               fresh = .true.
               cycle
            end if
            res%status = STATUS_LINE_SEARCH_FAILED
            exit
         end if

         if (qn_converged(self, f, f_new, x, x_new)) then
            x = x_new; f = f_new; g = g_new
            res%status = STATUS_CONVERGED
            exit
         end if

         ! New direction
         y = g_new - g
         since_restart = since_restart + 1
         if (since_restart >= period) then
            beta = 0
            since_restart = 0
         else
            select case (kind)
             case (1)
               dy = dot_product(d, y)
               if (dy /= 0) then
                  beta = dot_product(y - 2 * d * dot_product(y, y) / dy, g_new) / dy
                  eta_k = -1 / (norm2(d) * min(self%eta, norm2(g)))
                  beta = max(beta, eta_k)
               else
                  beta = 0
               end if
             case (2)
               beta = max(0._pr, dot_product(g_new, y) / dot_product(g, g))
             case (3)
               beta = dot_product(g_new, g_new) / dot_product(g, g)
            end select
         end if
         gd_prev = gd
         x = x_new; f = f_new; g = g_new
         d = -g + beta * d
         fresh = beta == 0

         if (ev%exhausted()) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if
      end do

      res%f = f
      res%grad = g
   end subroutine cg_solve
end module ForTimize__unconstrained_conjugate_gradient
