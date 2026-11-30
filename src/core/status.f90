module ForTimize__status
   !! Termination status codes reported in `OptimizeResult%status`.
   implicit none
   private

   integer, public, parameter :: STATUS_NOT_RUN = -1
      !! The optimizer has not been run yet.
   integer, public, parameter :: STATUS_CONVERGED = 0
      !! A convergence criterion was satisfied.
   integer, public, parameter :: STATUS_MAX_ITER = 1
      !! The maximum number of iterations was reached.
   integer, public, parameter :: STATUS_MAX_FEVALS = 2
      !! The maximum number of function evaluations was reached.
   integer, public, parameter :: STATUS_STOPPED_BY_USER = 3
      !! `Problem%monitor` requested to stop.
   integer, public, parameter :: STATUS_LINE_SEARCH_FAILED = 4
      !! The line search could not find an acceptable step.
   integer, public, parameter :: STATUS_INVALID_INPUT = 5
      !! The problem or the optimizer settings are invalid, or the
      !! optimizer does not support this kind of problem.
   integer, public, parameter :: STATUS_SOLVER_FAILED = 6
      !! The algorithm stopped without converging for an algorithm-specific
      !! reason, explained in `OptimizeResult%message`.

   public :: status_message

contains

   function status_message(status) result(msg)
      !! Default human readable message for a status code.
      integer, intent(in) :: status
      character(len=:), allocatable :: msg

      select case (status)
       case (STATUS_NOT_RUN)
         msg = "Optimizer not run"
       case (STATUS_CONVERGED)
         msg = "Converged"
       case (STATUS_MAX_ITER)
         msg = "Maximum number of iterations reached"
       case (STATUS_MAX_FEVALS)
         msg = "Maximum number of function evaluations reached"
       case (STATUS_STOPPED_BY_USER)
         msg = "Stopped by user monitor"
       case (STATUS_LINE_SEARCH_FAILED)
         msg = "Line search failed to find an acceptable step"
       case (STATUS_INVALID_INPUT)
         msg = "Invalid input"
       case (STATUS_SOLVER_FAILED)
         msg = "The solver failed"
       case default
         msg = "Unknown status"
      end select
   end function status_message
end module ForTimize__status
