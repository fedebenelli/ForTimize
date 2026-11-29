module ForTimize__least_squares_levenberg_marquardt
   !! Levenberg-Marquardt for nonlinear least squares.
   !!
   !! Wraps `lmder` from the modernized MINPACK
   !! (https://github.com/fortran-lang/minpack, MIT).
   !!
   !! Reference: J. J. Moré, The Levenberg-Marquardt algorithm:
   !! implementation and theory, Lecture Notes in Mathematics 630 (1978).
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_INVALID_INPUT, &
      STATUS_SOLVER_FAILED
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use minpack_module, only: lmder
   implicit none
   private

   public :: LevenbergMarquardt

   type, extends(Optimizer) :: LevenbergMarquardt
      !! Levenberg-Marquardt trust-region method for
      !! `LeastSquaresProblem`. Uses the Jacobian of the residuals (by finite
      !! differences unless the problem provides it).
      !!
      !! Converges when the relative reduction of \( \|r\| \) is at most
      !! `ftol`, the relative change of `x` is at most `xtol`, or the cosine
      !! of the angle between \( r \) and every column of the Jacobian is at
      !! most `gtol`.
      real(pr) :: factor = 100
         !! Initial step bound, `factor * ||diag * x||` (MINPACK `factor`)
   contains
      procedure :: solve => lm_solve
      procedure :: capabilities => lm_capabilities
      procedure :: name => lm_name
   end type LevenbergMarquardt

   type :: LMContext
      !! State shared with the MINPACK callback, which has no user argument.
      type(Evaluator) :: ev
      integer :: calls = 0 !! Progress calls (iflag = 0)
      integer :: max_iter = 0
      integer :: status = STATUS_CONVERGED !! Reason of a stop requested here
      logical :: stopped = .false.
   end type LMContext

   type(LMContext), pointer :: current => null()
      !! Context of the active call. Saved and restored around every call,
      !! so nested optimizations work (not thread safe).

contains

   function lm_name(self) result(name)
      class(LevenbergMarquardt), intent(in) :: self
      character(len=:), allocatable :: name
      name = "LevenbergMarquardt"
   end function lm_name

   function lm_capabilities(self) result(caps)
      class(LevenbergMarquardt), intent(in) :: self
      type(Capabilities) :: caps
      caps%uses_gradient = .true.
      caps%least_squares_only = .true.
   end function lm_capabilities

   recursive subroutine lm_solve(self, ev, x, res)
      class(LevenbergMarquardt), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(LMContext), target :: ctx
      type(LMContext), pointer :: previous
      integer :: m, n, info, nfev, njev, maxfev
      integer, allocatable :: ipvt(:)
      real(pr), allocatable :: fvec(:), fjac(:, :), diag(:), qtf(:)
      real(pr), allocatable :: wa1(:), wa2(:), wa3(:), wa4(:)

      n = size(x)
      m = ev%ls%m
      allocate (ipvt(n), fvec(m), fjac(m, n), diag(n), qtf(n))
      allocate (wa1(n), wa2(n), wa3(n), wa4(m))

      if (m < n) then
         res%status = STATUS_INVALID_INPUT
         res%message = "LevenbergMarquardt: needs at least as many residuals as variables"
         return
      end if

      ctx%ev = ev
      ctx%max_iter = self%max_iter
      maxfev = max(1, ev%max_fevals)

      previous => current
      current => ctx
      call lmder(lm_fcn, m, n, x, fvec, fjac, m, self%ftol, self%xtol, &
         self%gtol, maxfev, diag, 1, self%factor, 1, info, nfev, njev, &
         ipvt, qtf, wa1, wa2, wa3, wa4)
      current => previous
      ev = ctx%ev

      select case (info)
       case (1:4)
         res%status = STATUS_CONVERGED
       case (5)
         res%status = STATUS_MAX_FEVALS
       case (6:8)
         res%status = STATUS_SOLVER_FAILED
         res%message = "LevenbergMarquardt: tolerances too small, " // &
            "no further improvement is possible"
       case (:-1)
         res%status = ctx%status
       case default
         res%status = STATUS_INVALID_INPUT
         res%message = "LevenbergMarquardt: improper input parameters"
      end select

      res%f = 0.5_pr * sum(fvec**2)
      res%grad = matmul(fvec, fjac_at(x))
      ! lmder makes a progress call at the start of every iteration and one
      ! more at termination (ignored after a stop requested here)
      res%n_iter = max(ctx%calls - 1, 0)

   contains

      function fjac_at(x) result(jac)
         !! `lmder` overwrites `fjac`, so evaluate the final Jacobian again
         real(pr), intent(in) :: x(:)
         real(pr) :: jac(m, n)
         call ev%jacobian(x, jac)
      end function fjac_at
   end subroutine lm_solve

   recursive subroutine lm_fcn(m, n, x, fvec, fjac, ldfjac, iflag)
      integer, intent(in) :: m, n, ldfjac
      integer, intent(inout) :: iflag
      real(pr), intent(in) :: x(n)
      real(pr), intent(inout) :: fvec(m)
      real(pr), intent(inout) :: fjac(ldfjac, n)

      type(LMContext), pointer :: ctx

      ctx => current

      select case (iflag)
       case (0)
         ! Progress call at the start of each iteration (nprint = 1)
         if (ctx%stopped) return
         ctx%calls = ctx%calls + 1
         if (ctx%calls - 1 >= ctx%max_iter) then
            ctx%status = STATUS_MAX_ITER
            ctx%stopped = .true.
            iflag = -1
         else if (ctx%ev%report(ctx%calls, x, 0.5_pr * sum(fvec**2))) then
            ctx%status = STATUS_STOPPED_BY_USER
            ctx%stopped = .true.
            iflag = -1
         end if
       case (1)
         call ctx%ev%residuals(x, fvec)
       case (2)
         call ctx%ev%jacobian(x, fjac(:m, :))
      end select
   end subroutine lm_fcn
end module ForTimize__least_squares_levenberg_marquardt
