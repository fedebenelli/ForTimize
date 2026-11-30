module ForTimize__scalar_golden_section
   !! Golden section search for bounded one-dimensional minimization.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   implicit none
   private

   public :: GoldenSection

   real(pr), parameter :: ratio = (sqrt(5._pr) - 1) / 2

   type, extends(Optimizer) :: GoldenSection
      !! Golden section search inside `[lb, ub]`. It only compares function
      !! values, so it is robust for non-smooth unimodal functions, but
      !! slower than `Brent` on smooth ones. The initial guess is not used.
      !!
      !! Converges when the bracket is narrower than
      !! \( 2(\sqrt{\epsilon}|x| + \) `xtol`\( ) \).
   contains
      procedure :: solve => gs_solve
      procedure :: capabilities => gs_capabilities
      procedure :: name => gs_name
   end type GoldenSection

contains

   function gs_name(self) result(name)
      class(GoldenSection), intent(in) :: self
      character(len=:), allocatable :: name
      name = "GoldenSection"
   end function gs_name

   function gs_capabilities(self) result(caps)
      class(GoldenSection), intent(in) :: self
      type(Capabilities) :: caps
      caps%bounds = .true.
      caps%requires_bounds = .true.
      caps%scalar_only = .true.
   end function gs_capabilities

   recursive subroutine gs_solve(self, ev, x, res)
      class(GoldenSection), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      real(pr) :: a, b, c, d, fc, fd, xbest, fbest
      integer :: iter

      a = ev%prob%lb(1)
      b = ev%prob%ub(1)
      c = b - ratio * (b - a)
      d = a + ratio * (b - a)
      fc = ev%f([c])
      fd = ev%f([d])

      res%status = STATUS_MAX_ITER
      do iter = 1, self%max_iter
         res%n_iter = iter
         call best()

         if (b - a <= 2 * (sqrt(epsilon(1._pr)) * abs(xbest) + self%xtol)) then
            res%status = STATUS_CONVERGED
            exit
         end if
         if (ev%report(iter, [xbest], fbest)) then
            res%status = STATUS_STOPPED_BY_USER
            exit
         end if
         if (ev%exhausted()) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if

         if (fc < fd) then
            b = d
            d = c; fd = fc
            c = b - ratio * (b - a)
            fc = ev%f([c])
         else
            a = c
            c = d; fc = fd
            d = a + ratio * (b - a)
            fd = ev%f([d])
         end if
      end do

      call best()
      x(1) = xbest
      res%f = fbest

   contains

      subroutine best()
         if (fc < fd) then
            xbest = c; fbest = fc
         else
            xbest = d; fbest = fd
         end if
      end subroutine best
   end subroutine gs_solve
end module ForTimize__scalar_golden_section
