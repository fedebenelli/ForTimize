module scalar_fixtures
   use ForTimize, only: pr, Problem
   implicit none

   type, extends(Problem) :: AbsShift
      !! |x - 1|, non smooth, minimum at 1.
   contains
      procedure :: f => abs_f
   end type AbsShift

   type, extends(Problem) :: Linear
      !! f = x, minimum at the lower bound.
   contains
      procedure :: f => linear_f
   end type Linear

contains

   function abs_f(self, x) result(fx)
      class(AbsShift), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = abs(x(1) - 1)
   end function abs_f

   function linear_f(self, x) result(fx)
      class(Linear), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = x(1)
   end function linear_f
end module scalar_fixtures

program test_scalar
   !! Brent and GoldenSection on one-dimensional problems.
   use ForTimize, only: pr, Optimizer, OptimizeResult, Brent, GoldenSection, &
      minimize, STATUS_INVALID_INPUT
   use test_problems, only: Quartic1D, quartic_xopt, Sphere
   use scalar_fixtures, only: AbsShift, Linear
   use testing, only: check, check_close, finish
   implicit none

   type(Brent) :: br
   type(GoldenSection) :: gs

   call suite(br, "Brent")
   call suite(gs, "GoldenSection")
   call brent_specific()
   call finish()

contains

   subroutine suite(opt, name)
      class(Optimizer), intent(in out) :: opt
      character(len=*), intent(in) :: name

      type(OptimizeResult) :: res
      type(Quartic1D) :: quartic
      type(AbsShift) :: absf
      type(Linear) :: lin
      type(Sphere) :: sph
      real(pr) :: x(1), x2(2)

      quartic%lb = [0._pr]
      quartic%ub = [4._pr]
      x = 0.5_pr
      call minimize(quartic, x, res, opt)
      call check(res%success, name//" quartic converged")
      call check_close(x(1), quartic_xopt, 1e-6_pr, name//" quartic")
      call check_close(res%f, quartic%f(x), 0._pr, name//" res%f matches x")

      absf%lb = [-3._pr]
      absf%ub = [7._pr]
      x = 0
      call minimize(absf, x, res, opt)
      call check_close(x(1), 1._pr, 1e-6_pr, name//" non-smooth |x - 1|")

      lin%lb = [2._pr]
      lin%ub = [5._pr]
      x = 3
      call minimize(lin, x, res, opt)
      call check_close(x(1), 2._pr, 1e-6_pr, name//" minimum at the bound")

      x = 3
      deallocate (lin%lb, lin%ub)
      call minimize(lin, x, res, opt)
      call check(res%status == STATUS_INVALID_INPUT, name//" requires bounds")

      sph%lb = [-1._pr, -1._pr]
      sph%ub = [1._pr, 1._pr]
      x2 = 0.5_pr
      call minimize(sph, x2, res, opt)
      call check(res%status == STATUS_INVALID_INPUT, name//" rejects n > 1")
   end subroutine suite

   subroutine brent_specific()
      type(Quartic1D) :: quartic
      type(OptimizeResult) :: res
      type(GoldenSection) :: gs_
      real(pr) :: x(1)
      integer :: brent_evals

      quartic%lb = [0._pr]
      quartic%ub = [4._pr]

      x = 1
      call minimize(quartic, x, res)
      call check(res%solver == "Brent", "default 1-D optimizer is Brent")
      brent_evals = res%n_fevals

      x = 1
      call minimize(quartic, x, res, gs_)
      call check(brent_evals < res%n_fevals, "Brent needs fewer evaluations than golden section")

      quartic%lb = [3._pr]
      quartic%ub = [3._pr]
      x = 3
      call minimize(quartic, x, res, br)
      call check(res%success, "degenerate interval converges")
      call check_close(x(1), 3._pr, 0._pr, "degenerate interval")
   end subroutine brent_specific
end program test_scalar
