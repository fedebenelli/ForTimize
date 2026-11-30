module ForTimize__least_squares_bounded_levenberg_marquardt
   !! Projected Levenberg-Marquardt method for bound-constrained nonlinear
   !! least squares.
   !!
   !! References:
   !!
   !! - C. Kanzow, N. Yamashita and M. Fukushima, Levenberg-Marquardt methods
   !!   with strong local convergence properties for solving nonlinear
   !!   equations with convex constraints, Journal of Computational and
   !!   Applied Mathematics 172 (2004) 375-397.
   !! - H. B. Nielsen, Damping parameter in Marquardt's method, IMM-REP-1999-05,
   !!   Technical University of Denmark (1999).
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_SOLVER_FAILED
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use ForTimize__linalg, only: cholesky_solve
   implicit none
   private

   public :: BoundedLevenbergMarquardt

   type, extends(Optimizer) :: BoundedLevenbergMarquardt
      !! Levenberg-Marquardt for `LeastSquaresProblem` with optional bounds.
      !! Each step solves the damped Gauss-Newton system
      !! \( (J_F^T J_F + \lambda D) d_F = -g_F \) for the free variables
      !! (those not held at a bound by the gradient), with Marquardt's
      !! scaling \(D = \mathrm{diag}(J^T J)\), and projects the new point onto
      !! the box. The damping \(\lambda\) is updated from the ratio of actual
      !! to predicted reduction (Nielsen).
      !!
      !! Converges when the cosine of the angle between \(r\) and every
      !! free column of \(J\) is at most `gtol` (as in MINPACK), the step is
      !! at most `xtol` (relative), or two accepted steps in a row reduce
      !! \( \frac12 \|r\|^2 \) by at most `ftol` (relative).
      real(pr) :: damping = 1e-3_pr
         !! Initial \(\lambda\) (relative, since \(D\) scales it)
   contains
      procedure :: solve => blm_solve
      procedure :: capabilities => blm_capabilities
      procedure :: name => blm_name
   end type BoundedLevenbergMarquardt

contains

   function blm_name(self) result(name)
      class(BoundedLevenbergMarquardt), intent(in) :: self
      character(len=:), allocatable :: name
      name = "BoundedLevenbergMarquardt"
   end function blm_name

   function blm_capabilities(self) result(caps)
      class(BoundedLevenbergMarquardt), intent(in) :: self
      type(Capabilities) :: caps
      caps%uses_gradient = .true.
      caps%bounds = .true.
      caps%least_squares_only = .true.
   end function blm_capabilities

   recursive subroutine blm_solve(self, ev, x, res)
      class(BoundedLevenbergMarquardt), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      real(pr), allocatable :: r(:), rn(:), jac(:, :), a(:, :), af(:, :)
      real(pr), allocatable :: lb(:), ub(:), g(:), d(:), df(:), xn(:), s(:), dg(:)
      integer, allocatable :: idx(:)
      real(pr) :: f, fn, lambda, nu, pred, rho, amax
      integer :: n, m, iter, nf, i, small_steps
      logical :: ok, bounded, tiny_step

      n = size(x)
      m = ev%ls%m
      allocate (r(m), rn(m), jac(m, n), g(n), d(n), xn(n), s(n))
      bounded = ev%prob%has_bounds()
      if (bounded) then
         lb = ev%prob%lb
         ub = ev%prob%ub
      else
         allocate (lb(n), ub(n))
         lb = -huge(1._pr)
         ub = huge(1._pr)
      end if

      call ev%residuals(x, r)
      f = 0.5_pr * sum(r**2)
      call ev%jacobian(x, jac)
      a = matmul(transpose(jac), jac)
      g = matmul(r, jac)
      lambda = self%damping
      nu = 2
      small_steps = 0

      res%status = STATUS_MAX_ITER
      res%n_iter = 0
      do iter = 1, self%max_iter
         ! Free variables: not held at a bound by the gradient
         idx = pack([(i, i = 1, n)], .not. ((x <= lb .and. g > 0) .or. (x >= ub .and. g < 0)))
         nf = size(idx)
         if (nf == 0 .or. cosine(idx) <= self%gtol) then
            res%status = STATUS_CONVERGED
            exit
         end if

         ! Damped Gauss-Newton step on the free variables, projected
         af = a(idx, idx)
         amax = maxval([(a(i, i), i = 1, n)])
         dg = [(max(af(i, i), 1e-12_pr * amax, tiny(1._pr)), i = 1, nf)]
         do i = 1, nf
            af(i, i) = af(i, i) + lambda * dg(i)
         end do
         if (allocated(df)) deallocate (df)
         allocate (df(nf))
         call cholesky_solve(af, -g(idx), df, ok)
         if (.not. ok) then
            lambda = lambda * nu
            nu = 2 * nu
            cycle
         end if
         d = 0
         d(idx) = df
         xn = min(max(x + d, lb), ub)
         s = xn - x

         tiny_step = norm2(s) <= self%xtol * (norm2(x) + self%xtol)
         if (ev%exhausted()) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if

         call ev%residuals(xn, rn)
         fn = 0.5_pr * sum(rn**2)
         pred = -(dot_product(g, s) + 0.5_pr * dot_product(s, matmul(a, s)))
         if (pred > 0) then
            rho = (f - fn) / pred
         else
            rho = -1
         end if

         if (rho > 0 .and. fn < f) then
            ! Accept the step
            res%n_iter = res%n_iter + 1
            if (f - fn <= self%ftol * f) then
               small_steps = small_steps + 1
            else
               small_steps = 0
            end if
            x = xn
            r = rn
            f = fn
            call ev%jacobian(x, jac)
            a = matmul(transpose(jac), jac)
            g = matmul(r, jac)
            lambda = lambda * max(1._pr / 3, 1 - (2 * rho - 1)**3)
            nu = 2
            if (ev%report(res%n_iter, x, f)) then
               res%status = STATUS_STOPPED_BY_USER
               exit
            end if
            if (small_steps >= 2 .or. tiny_step) then
               res%status = STATUS_CONVERGED
               exit
            end if
         else if (tiny_step) then
            ! Not even a tiny step reduces the objective
            res%status = STATUS_CONVERGED
            exit
         else
            lambda = lambda * nu
            nu = 2 * nu
            if (lambda > huge(1._pr) / 4) then
               res%status = STATUS_SOLVER_FAILED
               res%message = "BoundedLevenbergMarquardt: no reduction is possible"
               exit
            end if
         end if
      end do

      res%f = f
      res%grad = g

   contains

      real(pr) function cosine(free)
         !! Largest cosine between `r` and the free columns of `jac`
         integer, intent(in) :: free(:)
         real(pr) :: rn, cn
         integer :: k
         cosine = 0
         rn = norm2(r)
         if (rn == 0) return
         do k = 1, size(free)
            cn = norm2(jac(:, free(k)))
            if (cn > 0) cosine = max(cosine, abs(g(free(k))) / (rn * cn))
         end do
      end function cosine
   end subroutine blm_solve
end module ForTimize__least_squares_bounded_levenberg_marquardt
