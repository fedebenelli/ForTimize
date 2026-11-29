module ForTimize__scalar_brent
   !! Brent's method for bounded one-dimensional minimization.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   implicit none
   private

   public :: Brent

   real(pr), parameter :: golden = (3 - sqrt(5._pr)) / 2

   type, extends(Optimizer) :: Brent
      !! Brent's method: golden section search combined with parabolic
      !! interpolation. Finds a local minimum of a one-dimensional problem
      !! inside the bounds `[lb, ub]`.
      !!
      !! The initial guess is used as the first point if it is strictly
      !! inside the bounds. Converges when the minimum is located within
      !! \( \sqrt{\epsilon}|x| + \) `xtol`.
      !!
      !! Reference: R. P. Brent, Algorithms for Minimization without
      !! Derivatives, Prentice-Hall (1973), procedure `localmin`.
   contains
      procedure :: solve => brent_solve
      procedure :: capabilities => brent_capabilities
      procedure :: name => brent_name
   end type Brent

contains

   function brent_name(self) result(name)
      class(Brent), intent(in) :: self
      character(len=:), allocatable :: name
      name = "Brent"
   end function brent_name

   function brent_capabilities(self) result(caps)
      class(Brent), intent(in) :: self
      type(Capabilities) :: caps
      caps%bounds = .true.
      caps%requires_bounds = .true.
      caps%scalar_only = .true.
   end function brent_capabilities

   recursive subroutine brent_solve(self, ev, x, res)
      class(Brent), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      real(pr) :: a, b, u, v, w, xx, fu, fv, fw, fx, xm, tol1, tol2
      real(pr) :: d, e, p, q, r
      logical :: golden_step
      integer :: iter

      a = ev%prob%lb(1)
      b = ev%prob%ub(1)

      if (a < x(1) .and. x(1) < b) then
         xx = x(1)
      else
         xx = a + golden * (b - a)
      end if
      v = xx
      w = xx
      d = 0
      e = 0
      fx = eval(xx)
      fv = fx
      fw = fx

      res%status = STATUS_MAX_ITER
      do iter = 1, self%max_iter
         res%n_iter = iter

         xm = 0.5_pr * (a + b)
         tol1 = sqrt(epsilon(1._pr)) * abs(xx) + self%xtol / 3
         tol2 = 2 * tol1

         if (abs(xx - xm) <= tol2 - 0.5_pr * (b - a)) then
            res%status = STATUS_CONVERGED
            exit
         end if

         if (ev%report(iter, [xx], fx)) then
            res%status = STATUS_STOPPED_BY_USER
            exit
         end if

         if (ev%exhausted()) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if

         golden_step = .true.
         if (abs(e) > tol1) then
            ! Try a parabola through x, v and w
            r = (xx - w) * (fx - fv)
            q = (xx - v) * (fx - fw)
            p = (xx - v) * q - (xx - w) * r
            q = 2 * (q - r)
            if (q > 0) p = -p
            q = abs(q)
            r = e
            e = d
            if (abs(p) < abs(0.5_pr * q * r) .and. p > q * (a - xx) &
                .and. p < q * (b - xx)) then
               d = p / q
               u = xx + d
               ! Do not evaluate too close to the bounds
               if (u - a < tol2 .or. b - u < tol2) d = sign(tol1, xm - xx)
               golden_step = .false.
            end if
         end if

         if (golden_step) then
            if (xx >= xm) then
               e = a - xx
            else
               e = b - xx
            end if
            d = golden * e
         end if

         if (abs(d) >= tol1) then
            u = xx + d
         else
            u = xx + sign(tol1, d)
         end if
         fu = eval(u)

         if (fu <= fx) then
            if (u >= xx) then
               a = xx
            else
               b = xx
            end if
            v = w; fv = fw
            w = xx; fw = fx
            xx = u; fx = fu
         else
            if (u < xx) then
               a = u
            else
               b = u
            end if
            if (fu <= fw .or. w == xx) then
               v = w; fv = fw
               w = u; fw = fu
            else if (fu <= fv .or. v == xx .or. v == w) then
               v = u; fv = fu
            end if
         end if
      end do

      x(1) = xx
      res%f = fx

   contains

      real(pr) function eval(t)
         real(pr), intent(in) :: t
         eval = ev%f([t])
      end function eval
   end subroutine brent_solve
end module ForTimize__scalar_brent
