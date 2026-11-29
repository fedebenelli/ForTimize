module ForTimize__unconstrained_lbfgs
   !! Limited-memory BFGS with a strong Wolfe line search.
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

   public :: LBFGS

   type, extends(Optimizer) :: LBFGS
      !! L-BFGS quasi-Newton method. Stores the last `memory` correction
      !! pairs instead of a dense matrix, so it scales to large problems.
      !!
      !! Same convergence tests as `BFGS`.
      !!
      !! Reference: Nocedal & Wright, Numerical Optimization, Algorithms 7.4
      !! and 7.5.
      integer :: memory = 10 !! Number of stored correction pairs
      real(pr) :: c1 = 1e-4_pr !! Sufficient decrease parameter
      real(pr) :: c2 = 0.9_pr !! Curvature parameter
   contains
      procedure :: solve => lbfgs_solve
      procedure :: capabilities => lbfgs_capabilities
      procedure :: name => lbfgs_name
   end type LBFGS

contains

   function lbfgs_name(self) result(name)
      class(LBFGS), intent(in) :: self
      character(len=:), allocatable :: name
      name = "LBFGS"
   end function lbfgs_name

   function lbfgs_capabilities(self) result(caps)
      class(LBFGS), intent(in) :: self
      type(Capabilities) :: caps
      caps%uses_gradient = .true.
   end function lbfgs_capabilities

   recursive subroutine lbfgs_solve(self, ev, x, res)
      class(LBFGS), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      real(pr) :: f, f_new, alpha, sy
      real(pr), dimension(size(x)) :: g, g_new, x_new, d
      real(pr), allocatable :: s(:, :), y(:, :), rho(:)
      logical :: ok
      integer :: n, m, k, newest, iter

      n = size(x)
      m = self%memory
      if (m < 1) then
         res%status = STATUS_INVALID_INPUT
         res%message = "LBFGS: memory must be positive"
         return
      end if
      allocate (s(n, m), y(n, m), rho(m))
      k = 0 ! number of stored pairs
      newest = 0 ! column of the newest pair (circular storage)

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

         call direction(g, d)
         if (.not. dot_product(g, d) < 0) then
            k = 0
            d = -g
         end if

         alpha = 1
         if (k == 0) alpha = min(1._pr, 1 / norm2(g))

         call strong_wolfe(ev, x, f, g, d, alpha, self%c1, self%c2, &
            x_new, f_new, g_new, ok)

         if (.not. ok) then
            if (ev%exhausted()) then
               res%status = STATUS_MAX_FEVALS
               exit
            else if (k > 0) then
               ! Forget the memory and retry along steepest descent
               k = 0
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

         sy = dot_product(x_new - x, g_new - g)
         if (sy > sqrt(epsilon(1._pr)) * norm2(x_new - x) * norm2(g_new - g)) then
            newest = mod(newest, m) + 1
            s(:, newest) = x_new - x
            y(:, newest) = g_new - g
            rho(newest) = 1 / sy
            k = min(k + 1, m)
         end if

         x = x_new; f = f_new; g = g_new

         if (ev%exhausted()) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if
      end do

      res%f = f
      res%grad = g

   contains

      subroutine direction(g, d)
         !! Two-loop recursion: d = -H g
         real(pr), intent(in) :: g(:)
         real(pr), intent(out) :: d(:)
         real(pr) :: q(size(g)), a(m), b, gamma
         integer :: i, j

         q = g
         j = newest
         do i = 1, k
            a(j) = rho(j) * dot_product(s(:, j), q)
            q = q - a(j) * y(:, j)
            j = j - 1
            if (j == 0) j = m
         end do

         gamma = 1
         if (k > 0) gamma = 1 / (rho(newest) * dot_product(y(:, newest), y(:, newest)))
         d = gamma * q

         ! Oldest to newest
         do i = 1, k
            j = j + 1
            if (j > m) j = 1
            b = rho(j) * dot_product(y(:, j), d)
            d = d + s(:, j) * (a(j) - b)
         end do
         d = -d
      end subroutine direction
   end subroutine lbfgs_solve
end module ForTimize__unconstrained_lbfgs
