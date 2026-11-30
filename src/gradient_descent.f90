module ForTimize__unconstrained_gradient_descent
   !! Steepest descent with a backtracking (Armijo) line search.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_LINE_SEARCH_FAILED
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use ForTimize__unconstrained_line_search, only: backtracking
   implicit none
   private

   public :: GradientDescent

   type, extends(Optimizer) :: GradientDescent
      !! Steepest descent, \( x_{k+1} = x_k - \alpha_k \nabla f(x_k) \),
      !! with \( \alpha_k \) chosen by backtracking.
      !!
      !! Mostly useful as a baseline: it converges slowly on ill-conditioned
      !! problems.
      !!
      !! Converges when \( \|\nabla f\|_\infty \le \) `gtol`, or when both the
      !! change of `f` and the step are small relative to `ftol` and `xtol`.
      real(pr) :: initial_step = 1 !! First trial step of the line search
      real(pr) :: c1 = 1e-4_pr !! Armijo sufficient decrease parameter
      real(pr) :: shrink = 0.5_pr !! Backtracking reduction factor
   contains
      procedure :: solve => gd_solve
      procedure :: capabilities => gd_capabilities
      procedure :: name => gd_name
   end type GradientDescent

contains

   function gd_name(self) result(name)
      class(GradientDescent), intent(in) :: self
      character(len=:), allocatable :: name
      name = "GradientDescent"
   end function gd_name

   function gd_capabilities(self) result(caps)
      class(GradientDescent), intent(in) :: self
      type(Capabilities) :: caps
      caps%uses_gradient = .true.
   end function gd_capabilities

   recursive subroutine gd_solve(self, ev, x, res)
      class(GradientDescent), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      real(pr) :: f, f_new, g(size(x)), x_new(size(x)), alpha
      logical :: ok
      integer :: iter

      call ev%fg(x, f, g)
      alpha = self%initial_step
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

         call backtracking(ev, x, f, g, -g, alpha, self%c1, self%shrink, &
            x_new, f_new, ok)

         if (.not. ok) then
            if (ev%exhausted()) then
               res%status = STATUS_MAX_FEVALS
            else
               res%status = STATUS_LINE_SEARCH_FAILED
            end if
            exit
         end if

         if (abs(f - f_new) <= self%ftol * (1 + abs(f)) &
            .and. norm2(x_new - x) <= self%xtol * (1 + norm2(x))) then
            x = x_new
            f = f_new
            call ev%grad(x, g)
            res%status = STATUS_CONVERGED
            exit
         end if

         x = x_new
         f = f_new
         call ev%grad(x, g)

         if (ev%exhausted()) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if

         ! Let the step grow again after a successful iteration
         alpha = 2 * alpha
      end do

      res%f = f
      res%grad = g
   end subroutine gd_solve
end module ForTimize__unconstrained_gradient_descent
