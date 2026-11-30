module ForTimize__result
   !! Result of an optimization.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_NOT_RUN, status_message
   implicit none
   private

   public :: OptimizeResult

   type :: OptimizeResult
      real(pr), allocatable :: x(:) !! Final point
      real(pr) :: f = huge(1._pr) !! Objective value at `x`
      real(pr), allocatable :: grad(:)
         !! Gradient at `x` (only set by gradient-based optimizers)
      integer :: n_iter = 0 !! Iterations performed
      integer :: n_fevals = 0 !! Objective evaluations
      integer :: n_gevals = 0 !! Gradient evaluations
      integer :: status = STATUS_NOT_RUN !! Termination status (`STATUS_*`)
      logical :: success = .false. !! `status == STATUS_CONVERGED`
      character(len=:), allocatable :: message !! Termination message
      character(len=:), allocatable :: solver !! Name of the optimizer used
   contains
      procedure :: print => result_print
   end type OptimizeResult

contains

   subroutine result_print(self, unit)
      !! Print a short summary of the result.
      use iso_fortran_env, only: output_unit
      class(OptimizeResult), intent(in) :: self
      integer, optional, intent(in) :: unit !! Output unit (default: stdout)

      integer :: u

      u = output_unit
      if (present(unit)) u = unit

      if (allocated(self%solver)) write (u, '(a, a)') "solver:   ", self%solver
      if (allocated(self%message)) then
         write (u, '(a, a)') "message:  ", self%message
      else
         write (u, '(a, a)') "message:  ", status_message(self%status)
      end if
      write (u, '(a, l1)') "success:  ", self%success
      write (u, '(a, es16.8)') "f:       ", self%f
      if (allocated(self%x)) write (u, '(a, *(es16.8))') "x:       ", self%x
      write (u, '(a, i0, a, i0, a, i0)') "n_iter:   ", self%n_iter, &
         "   n_fevals: ", self%n_fevals, "   n_gevals: ", self%n_gevals
   end subroutine result_print
end module ForTimize__result
