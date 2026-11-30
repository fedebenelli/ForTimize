module ForTimize__bounded_lbfgsb
   !! L-BFGS-B for bound-constrained problems.
   !!
   !! Wraps the modern Fortran L-BFGS-B 3.0 of Jacob Williams
   !! (https://github.com/jacobwilliams/lbfgsb, BSD-3), through its reverse
   !! communication interface `setulb`.
   !!
   !! References: R. H. Byrd, P. Lu, J. Nocedal, C. Zhu, A limited memory
   !! algorithm for bound constrained optimization, SIAM J. Sci. Comput. 16
   !! (1995) 1190-1208. J. L. Morales, J. Nocedal, Remark on "Algorithm 778",
   !! ACM Trans. Math. Softw. 38 (2011).
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_LINE_SEARCH_FAILED, &
      STATUS_INVALID_INPUT
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use lbfgsb_module, only: setulb
   implicit none
   private

   public :: LBFGSB

   type, extends(Optimizer) :: LBFGSB
      !! Limited-memory quasi-Newton method with bounds (L-BFGS-B)
      !! `lb <= x <= ub`. Bounds are optional, and a bound of `-huge`/`huge`
      !! (or infinity) is ignored.
      !!
      !! Converges when the largest component of the projected gradient is at
      !! most `gtol`, or the relative reduction of `f` in an iteration is at
      !! most `ftol`.
      integer :: memory = 10 !! Number of stored correction pairs
   contains
      procedure :: solve => lbfgsb_solve
      procedure :: capabilities => lbfgsb_capabilities
      procedure :: name => lbfgsb_name
   end type LBFGSB

contains

   function lbfgsb_name(self) result(name)
      class(LBFGSB), intent(in) :: self
      character(len=:), allocatable :: name
      name = "LBFGSB"
   end function lbfgsb_name

   function lbfgsb_capabilities(self) result(caps)
      class(LBFGSB), intent(in) :: self
      type(Capabilities) :: caps
      caps%uses_gradient = .true.
      caps%bounds = .true.
   end function lbfgsb_capabilities

   recursive subroutine lbfgsb_solve(self, ev, x, res)
      class(LBFGSB), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      integer :: n, m, iter
      integer, allocatable :: nbd(:), iwa(:)
      real(pr), allocatable :: wa(:)
      real(pr), dimension(size(x)) :: lower, upper, g, x_best, g_best
      real(pr) :: f, f_best, factr
      character(len=60) :: task, csave
      logical :: lsave(4)
      integer :: isave(44)
      real(pr) :: dsave(29)

      n = size(x)
      m = self%memory
      if (m < 1) then
         res%status = STATUS_INVALID_INPUT
         res%message = "LBFGSB: memory must be positive"
         return
      end if

      allocate (nbd(n), iwa(3 * n), wa(2 * m * n + 5 * n + 11 * m * m + 8 * m))
      call bound_types()

      factr = self%ftol / epsilon(1._pr)
      iter = 0
      f_best = huge(1._pr)
      x_best = x
      g_best = 0
      res%status = STATUS_MAX_ITER

      task = "START"
      do
         call setulb(n, m, x, lower, upper, nbd, f, g, factr, self%gtol, &
            wa, iwa, task, -1, csave, lsave, isave, dsave)

         if (task(1:2) == "FG") then
            if (ev%exhausted()) then
               res%status = STATUS_MAX_FEVALS
               exit
            end if
            call ev%fg(x, f, g)
            if (f < f_best) call keep()

         else if (task(1:5) == "NEW_X") then
            iter = iter + 1
            call keep()
            if (ev%report(iter, x, f)) then
               res%status = STATUS_STOPPED_BY_USER
               exit
            end if
            if (iter >= self%max_iter) then
               res%status = STATUS_MAX_ITER
               exit
            end if

         else if (task(1:4) == "CONV") then
            call keep()
            res%status = STATUS_CONVERGED
            exit

         else if (task(1:4) == "ABNO") then
            res%status = STATUS_LINE_SEARCH_FAILED
            res%message = "LBFGSB: " // trim(task)
            exit

         else
            res%status = STATUS_INVALID_INPUT
            res%message = "LBFGSB: " // trim(task)
            exit
         end if
      end do

      x = x_best
      res%f = f_best
      res%grad = g_best
      res%n_iter = iter

   contains

      subroutine keep()
         x_best = x
         f_best = f
         g_best = g
      end subroutine keep

      subroutine bound_types()
         !! nbd: 0 unbounded, 1 lower bound only, 2 both, 3 upper bound only
         logical :: has_lower(n), has_upper(n)

         lower = 0
         upper = 0
         has_lower = .false.
         has_upper = .false.
         if (ev%prob%has_bounds()) then
            lower = ev%prob%lb
            upper = ev%prob%ub
            has_lower = lower > -huge(1._pr)
            has_upper = upper < huge(1._pr)
         end if
         where (has_lower .and. has_upper)
            nbd = 2
         elsewhere (has_lower)
            nbd = 1
         elsewhere (has_upper)
            nbd = 3
         elsewhere
            nbd = 0
         end where
      end subroutine bound_types
   end subroutine lbfgsb_solve
end module ForTimize__bounded_lbfgsb
