module testing
   !! Minimal assertion helpers. Call `finish()` at the end of each test
   !! program: it fails the program if any check failed.
   use ForTimize, only: pr
   implicit none
   private

   public :: check, check_close, finish

   integer, save :: n_checks = 0, n_failed = 0

   interface check_close
      module procedure check_close_scalar, check_close_array
   end interface check_close

contains

   subroutine check(condition, msg)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: msg
      n_checks = n_checks + 1
      if (.not. condition) then
         n_failed = n_failed + 1
         print '(a, a)', "FAILED: ", msg
      end if
   end subroutine check

   subroutine check_close_scalar(actual, expected, tol, msg)
      real(pr), intent(in) :: actual, expected, tol
      character(len=*), intent(in) :: msg
      call check(abs(actual - expected) <= tol, msg)
      if (.not. abs(actual - expected) <= tol) &
         print '(2x, "got ", es16.8, " expected ", es16.8)', actual, expected
   end subroutine check_close_scalar

   subroutine check_close_array(actual, expected, tol, msg)
      real(pr), intent(in) :: actual(:), expected(:), tol
      character(len=*), intent(in) :: msg
      logical :: ok
      ok = size(actual) == size(expected)
      if (ok) ok = maxval(abs(actual - expected)) <= tol
      call check(ok, msg)
      if (.not. ok) then
         print '(2x, "got      ", *(es16.8))', actual
         print '(2x, "expected ", *(es16.8))', expected
      end if
   end subroutine check_close_array

   subroutine finish()
      print '(i0, a, i0, a)', n_checks - n_failed, "/", n_checks, " checks passed"
      if (n_failed > 0) error stop 1
   end subroutine finish
end module testing
