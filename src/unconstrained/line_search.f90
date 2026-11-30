module ForTimize__unconstrained_line_search
   !! Line searches shared by the gradient-based optimizers.
   use ForTimize__constants, only: pr
   use ForTimize__evaluator, only: Evaluator
   implicit none
   private

   public :: backtracking, strong_wolfe

contains

   recursive subroutine backtracking(ev, x, f, g, d, alpha, c1, shrink, x_new, f_new, ok)
      !! Backtracking line search with the Armijo (sufficient decrease)
      !! condition \( f(x + \alpha d) \le f(x) + c_1 \alpha \nabla f^T d \).
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in) :: x(:) !! Current point
      real(pr), intent(in) :: f !! Objective at `x`
      real(pr), intent(in) :: g(:) !! Gradient at `x`
      real(pr), intent(in) :: d(:) !! Search direction
      real(pr), intent(in out) :: alpha !! Initial step in, accepted step out
      real(pr), intent(in) :: c1 !! Sufficient decrease parameter
      real(pr), intent(in) :: shrink !! Step reduction factor, in (0, 1)
      real(pr), intent(out) :: x_new(:) !! Accepted point
      real(pr), intent(out) :: f_new !! Objective at `x_new`
      logical, intent(out) :: ok !! `.false.` if no acceptable step was found

      integer, parameter :: max_trials = 60
      real(pr) :: slope
      integer :: k

      ok = .false.
      x_new = x
      f_new = f

      slope = dot_product(g, d)
      if (.not. slope < 0) return ! not a descent direction

      do k = 1, max_trials
         x_new = x + alpha * d
         f_new = ev%f(x_new)
         if (f_new <= f + c1 * alpha * slope) then
            ok = .true.
            return
         end if
         if (ev%exhausted()) exit
         alpha = alpha * shrink
      end do

      x_new = x
      f_new = f
   end subroutine backtracking

   recursive subroutine strong_wolfe(ev, x, f, g, d, alpha, c1, c2, &
      x_new, f_new, g_new, ok)
      !! Line search for the strong Wolfe conditions
      !!
      !! \( f(x + \alpha d) \le f(x) + c_1 \alpha \nabla f^T d \) and
      !! \( |\nabla f(x + \alpha d)^T d| \le c_2 |\nabla f^T d| \),
      !!
      !! using bracketing and zoom with safeguarded cubic interpolation
      !! (Nocedal & Wright, Numerical Optimization, Algorithms 3.5 and 3.6).
      !! If the curvature condition cannot be met it still accepts the best
      !! point found when that point satisfies sufficient decrease.
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in) :: x(:) !! Current point
      real(pr), intent(in) :: f !! Objective at `x`
      real(pr), intent(in) :: g(:) !! Gradient at `x`
      real(pr), intent(in) :: d(:) !! Search direction (must be of descent)
      real(pr), intent(in out) :: alpha !! Initial step in, accepted step out
      real(pr), intent(in) :: c1 !! Sufficient decrease parameter
      real(pr), intent(in) :: c2 !! Curvature parameter, `c1 < c2 < 1`
      real(pr), intent(out) :: x_new(:) !! Accepted point
      real(pr), intent(out) :: f_new !! Objective at `x_new`
      real(pr), intent(out) :: g_new(:) !! Gradient at `x_new`
      logical, intent(out) :: ok !! `.false.` if no acceptable step was found

      integer, parameter :: max_bracket = 40, max_zoom = 40
      real(pr), parameter :: alpha_max = 1e10_pr

      real(pr) :: dphi0, a_prev, f_prev, dphi_prev, dphi
      real(pr) :: a_lo, a_hi, f_lo, f_hi, d_lo, d_hi, a_best
      real(pr) :: x_lo(size(x)), g_lo(size(x))
      integer :: i

      ok = .false.
      x_new = x
      f_new = f
      g_new = g

      dphi0 = dot_product(g, d)
      if (.not. dphi0 < 0) return

      ! Points with sufficient decrease seen so far (for the fallback)
      ! (x_lo, g_lo, f_lo) is the point at step a_best
      x_lo = x
      g_lo = g
      f_lo = f
      a_lo = 0
      a_best = 0

      a_prev = 0
      f_prev = f
      dphi_prev = dphi0

      bracket: do i = 1, max_bracket
         call evaluate(alpha, f_new, dphi)

         if (.not. (f_new <= f + c1 * alpha * dphi0) &
            .or. (i > 1 .and. f_new >= f_prev)) then
            a_lo = a_prev; f_lo = f_prev; d_lo = dphi_prev
            a_hi = alpha; f_hi = f_new; d_hi = dphi
            call zoom()
            return
         end if

         ! `alpha` satisfies sufficient decrease from here on
         if (abs(dphi) <= -c2 * dphi0) then
            ok = .true.
            return
         end if

         x_lo = x_new; g_lo = g_new; f_lo = f_new; a_best = alpha

         if (dphi >= 0) then
            a_lo = alpha; f_lo = f_new; d_lo = dphi
            a_hi = a_prev; f_hi = f_prev; d_hi = dphi_prev
            call zoom()
            return
         end if

         if (ev%exhausted() .or. alpha >= alpha_max) exit bracket

         a_prev = alpha; f_prev = f_new; dphi_prev = dphi
         alpha = min(2 * alpha, alpha_max)
      end do bracket

      ! Could not bracket: accept the last point with sufficient decrease
      call accept_lo()

   contains

      subroutine evaluate(a, fa, da)
         real(pr), intent(in) :: a
         real(pr), intent(out) :: fa, da
         x_new = x + a * d
         call ev%fg(x_new, fa, g_new)
         da = dot_product(g_new, d)
      end subroutine evaluate

      subroutine accept_lo()
         !! Fall back to the best point with sufficient decrease, if any.
         if (a_best > 0) then
            alpha = a_best
            x_new = x_lo
            g_new = g_lo
            f_new = f_lo
            ok = f_lo < f
         else
            x_new = x
            f_new = f
            g_new = g
         end if
      end subroutine accept_lo

      subroutine zoom()
         !! Shrink the bracket [a_lo, a_hi] until a point satisfies the
         !! strong Wolfe conditions. `a_lo` always has sufficient decrease
         !! and the lowest objective of the bracket.
         real(pr) :: a, fa, da, lo, hi, width
         integer :: j

         do j = 1, max_zoom
            lo = min(a_lo, a_hi)
            hi = max(a_lo, a_hi)
            width = hi - lo
            if (width <= epsilon(1._pr) * max(1._pr, hi)) exit
            if (ev%exhausted()) exit

            a = cubic_min(a_lo, f_lo, d_lo, a_hi, f_hi, d_hi)
            if (.not. (a >= lo + 0.1_pr * width .and. a <= hi - 0.1_pr * width)) &
               a = 0.5_pr * (lo + hi)

            call evaluate(a, fa, da)

            if (.not. (fa <= f + c1 * a * dphi0) .or. fa >= f_lo) then
               a_hi = a; f_hi = fa; d_hi = da
            else
               if (abs(da) <= -c2 * dphi0) then
                  alpha = a
                  f_new = fa
                  ok = .true.
                  return
               end if
               if (da * (a_hi - a_lo) >= 0) then
                  a_hi = a_lo; f_hi = f_lo; d_hi = d_lo
               end if
               a_lo = a; f_lo = fa; d_lo = da
               x_lo = x_new; g_lo = g_new; a_best = a
            end if
         end do

         call accept_lo()
      end subroutine zoom
   end subroutine strong_wolfe

   pure function cubic_min(a, fa, da, b, fb, db) result(xmin)
      !! Minimizer of the cubic interpolating f and f' at `a` and `b`.
      !! Returns a huge value if it does not exist.
      real(pr), intent(in) :: a, fa, da, b, fb, db
      real(pr) :: xmin
      real(pr) :: d1, d2sq, d2, den

      xmin = huge(1._pr)
      if (a == b) return
      d1 = da + db - 3 * (fa - fb) / (a - b)
      d2sq = d1**2 - da * db
      if (.not. d2sq >= 0) return
      d2 = sign(sqrt(d2sq), b - a)
      den = db - da + 2 * d2
      if (den == 0) return
      xmin = b - (b - a) * (db + d2 - d1) / den
   end function cubic_min
end module ForTimize__unconstrained_line_search
