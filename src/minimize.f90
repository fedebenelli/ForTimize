module ForTimize__minimize
   !! Entry point `minimize` with automatic optimizer selection.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_INVALID_INPUT
   use ForTimize__problem, only: Problem, ConstrainedProblem, LeastSquaresProblem
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer
   use ForTimize__unconstrained_nelder_mead, only: NelderMead
   use ForTimize__unconstrained_lbfgs, only: LBFGS
   use ForTimize__scalar_brent, only: Brent
   use ForTimize__bounded_lbfgsb, only: LBFGSB
   use ForTimize__constrained_slsqp, only: SLSQP
   use ForTimize__least_squares_levenberg_marquardt, only: LevenbergMarquardt
   implicit none
   private

   public :: minimize, default_optimizer

contains

   recursive subroutine minimize(prob, x, res, opt)
      !! Minimize `prob` starting from `x`. On exit `x` is the best point.
      !!
      !! If `opt` is not given a suitable one is chosen with
      !! `default_optimizer`.
      class(Problem), target, intent(in out) :: prob !! Problem to minimize
      real(pr), intent(in out) :: x(:) !! Initial guess and final point
      type(OptimizeResult), intent(out) :: res !! Optimization result
      class(Optimizer), optional, intent(in out) :: opt
         !! Optimizer to use

      class(Optimizer), allocatable :: chosen

      if (present(opt)) then
         call opt%minimize(prob, x, res)
         return
      end if

      call default_optimizer(prob, size(x), chosen)
      if (.not. allocated(chosen)) then
         res%status = STATUS_INVALID_INPUT
         res%message = "No default optimizer is available yet for this kind of problem"
         res%x = x
         return
      end if
      call chosen%minimize(prob, x, res)
   end subroutine minimize

   subroutine default_optimizer(prob, n, opt)
      !! Choose an optimizer suited to `prob` with `n` variables. `opt` is
      !! left unallocated if there is none.
      !!
      !! - nonlinear constraints: `SLSQP`
      !! - 1-D with bounds: `Brent`
      !! - other problems with bounds: `LBFGSB`
      !! - least squares (at least as many residuals as variables):
      !!   `LevenbergMarquardt`
      !! - unconstrained with an analytic gradient, or more than
      !!   `nelder_mead_max_n` variables: `LBFGS`
      !! - other unconstrained problems: `NelderMead`
      class(Problem), intent(in) :: prob
      integer, intent(in) :: n
      class(Optimizer), allocatable, intent(out) :: opt

      integer, parameter :: nelder_mead_max_n = 10

      select type (prob)
       class is (ConstrainedProblem)
         if (prob%n_constraints() > 0) then
            allocate (SLSQP :: opt)
            return
         end if
      end select

      if (prob%has_bounds()) then
         if (n == 1) then
            allocate (Brent :: opt)
         else
            allocate (LBFGSB :: opt)
         end if
         return
      end if

      select type (prob)
       class is (LeastSquaresProblem)
         if (prob%m >= n) then
            allocate (LevenbergMarquardt :: opt)
            return
         end if
      end select

      if (prob%has_gradient() .or. n > nelder_mead_max_n) then
         allocate (LBFGS :: opt)
      else
         allocate (NelderMead :: opt)
      end if
   end subroutine default_optimizer
end module ForTimize__minimize
