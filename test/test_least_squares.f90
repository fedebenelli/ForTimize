module least_squares_fixtures
   use ForTimize, only: pr, LeastSquaresProblem, Problem, OptimizeResult, &
      LevenbergMarquardt, minimize
   implicit none

   type, extends(LeastSquaresProblem) :: NoisyLine
      !! Fit y = a + b t to noisy data (nonzero residual at the optimum).
      real(pr) :: t(6) = [0, 1, 2, 3, 4, 5]
      real(pr) :: y(6) = [1.1_pr, 2.9_pr, 5.2_pr, 6.8_pr, 9.1_pr, 11.0_pr]
   contains
      procedure :: residuals => line_residuals
   end type NoisyLine

   type, extends(LeastSquaresProblem) :: Shifted
      !! r = [y - a, y - 1]; least squares solution y = (a + 1) / 2
      real(pr) :: a = 0
   contains
      procedure :: residuals => shifted_residuals
   end type Shifted

   type, extends(Problem) :: Outer
      !! F(a) = min_y ||r(y; a)||^2 / 2 + (a - 3)^2, minimum at a = 7/3
   contains
      procedure :: f => outer_f
   end type Outer

contains

   subroutine line_residuals(self, x, r)
      class(NoisyLine), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: r(:)
      r = x(1) + x(2) * self%t - self%y
   end subroutine line_residuals

   subroutine shifted_residuals(self, x, r)
      class(Shifted), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: r(:)
      r = [x(1) - self%a, x(1) - 1]
   end subroutine shifted_residuals

   recursive function outer_f(self, x) result(fx)
      class(Outer), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      type(Shifted) :: inner
      type(LevenbergMarquardt) :: lm
      type(OptimizeResult) :: res
      real(pr) :: y(1)
      inner%m = 2
      inner%a = x(1)
      y = 0
      call minimize(inner, y, res, lm)
      fx = 2 * res%f + (x(1) - 3)**2
   end function outer_f
end module least_squares_fixtures

program test_least_squares
   !! LevenbergMarquardt and BoundedLevenbergMarquardt on nonlinear least
   !! squares.
   use ForTimize, only: pr, OptimizeResult, LevenbergMarquardt, BFGS, &
      BoundedLevenbergMarquardt, &
      NelderMead, minimize, STATUS_INVALID_INPUT, STATUS_STOPPED_BY_USER, &
      STATUS_MAX_ITER
   use test_problems, only: ExpFit, expfit_problem, expfit_xopt, Sphere
   use least_squares_fixtures, only: NoisyLine, Outer
   use testing, only: check, check_close, finish
   implicit none

   call exact_fit()
   call noisy_fit()
   call validation()
   call nested()
   call bounded()
   call finish()

contains

   subroutine exact_fit()
      type(ExpFit) :: fit
      type(LevenbergMarquardt) :: lm
      type(OptimizeResult) :: res
      real(pr) :: x(2)

      fit = expfit_problem()
      x = [1._pr, 0._pr]
      call minimize(fit, x, res, lm)
      call check(res%success, "LM exponential fit converged")
      call check_close(x, expfit_xopt, 1e-8_pr, "LM exponential fit")
      call check(res%n_iter < 30, "LM needs few iterations")

      fit%analytic = .false.
      x = [1._pr, 0._pr]
      call minimize(fit, x, res, lm)
      call check(res%success, "LM exponential fit (FD Jacobian) converged")
      call check_close(x, expfit_xopt, 1e-6_pr, "LM exponential fit (FD Jacobian)")

      x = [1._pr, 0._pr]
      call minimize(fit, x, res)
      call check(res%solver == "LevenbergMarquardt", "default least squares optimizer is LM")
   end subroutine exact_fit

   subroutine noisy_fit()
      !! Compare with the closed-form linear least squares solution.
      type(NoisyLine) :: line
      type(LevenbergMarquardt) :: lm
      type(OptimizeResult) :: res
      real(pr) :: x(2), tm, ym, b, a

      line%m = 6
      tm = sum(line%t) / 6
      ym = sum(line%y) / 6
      b = sum((line%t - tm) * (line%y - ym)) / sum((line%t - tm)**2)
      a = ym - b * tm

      x = 0
      call minimize(line, x, res, lm)
      call check(res%success, "LM noisy line converged")
      call check_close(x, [a, b], 1e-8_pr, "LM noisy line matches linear regression")
      call check(res%f > 0, "LM noisy line has a nonzero residual")
      call check(maxval(abs(res%grad)) < 1e-6_pr, "LM gradient at the solution")
   end subroutine noisy_fit

   subroutine validation()
      type(Sphere) :: sph
      type(ExpFit) :: fit
      type(LevenbergMarquardt) :: lm
      type(OptimizeResult) :: res
      real(pr) :: x(2), x20(20)

      x = 1
      call minimize(sph, x, res, lm)
      call check(res%status == STATUS_INVALID_INPUT, "LM rejects a plain Problem")

      fit = expfit_problem()
      x20 = 1
      call minimize(fit, x20, res, lm)
      call check(res%status == STATUS_INVALID_INPUT, "LM rejects m < n")

      lm%max_iter = 2
      x = [1._pr, 0._pr]
      call minimize(fit, x, res, lm)
      call check(res%status == STATUS_MAX_ITER, "LM honours max_iter")
      call check(res%status /= STATUS_STOPPED_BY_USER, "LM status")
   end subroutine validation

   subroutine nested()
      type(Outer) :: prob
      type(NelderMead) :: nm
      type(OptimizeResult) :: res
      real(pr) :: a(1)
      a = 0
      nm%ftol = 1e-10_pr
      call minimize(prob, a, res, nm)
      call check(res%success, "nested LM inside NelderMead converges")
      call check_close(a(1), 7._pr / 3._pr, 1e-4_pr, "nested LM solution")
   end subroutine nested

   subroutine bounded()
      type(ExpFit) :: fit
      type(NoisyLine) :: line
      type(BoundedLevenbergMarquardt) :: blm
      type(OptimizeResult) :: res
      real(pr) :: x(2), a, b, e(10)

      ! Without bounds it is a plain Levenberg-Marquardt method
      fit = expfit_problem()
      x = [1._pr, 0._pr]
      call minimize(fit, x, res, blm)
      call check(res%success, "BoundedLM exponential fit converged")
      call check_close(x, expfit_xopt, 1e-8_pr, "BoundedLM exponential fit")
      call check(res%n_iter < 30, "BoundedLM needs few iterations")

      fit%analytic = .false.
      x = [1._pr, 0._pr]
      call minimize(fit, x, res, blm)
      call check_close(x, expfit_xopt, 1e-6_pr, "BoundedLM exponential fit (FD Jacobian)")

      line%m = 6
      x = 0
      call minimize(line, x, res, blm)
      b = sum((line%t - 2.5_pr) * (line%y - sum(line%y) / 6)) / sum((line%t - 2.5_pr)**2)
      a = sum(line%y) / 6 - b * 2.5_pr
      call check_close(x, [a, b], 1e-7_pr, "BoundedLM noisy line matches linear regression")

      ! Active bound on the rate: b = -0.4, and a is the linear least
      ! squares amplitude for that rate
      fit%analytic = .true.
      fit%lb = [0._pr, -0.4_pr]
      fit%ub = [10._pr, 0._pr]
      x = [1._pr, -0.1_pr]
      call minimize(fit, x, res, blm)
      e = exp(-0.4_pr * fit%t)
      call check(res%success, "BoundedLM active bound converged")
      call check_close(x(2), -0.4_pr, 0._pr, "BoundedLM stays on the bound")
      call check_close(x(1), sum(fit%y * e) / sum(e**2), 1e-8_pr, "BoundedLM amplitude on the bound")

      x = [1._pr, -0.1_pr]
      call minimize(fit, x, res)
      call check(res%solver == "BoundedLevenbergMarquardt", &
         "default for bounded least squares is BoundedLevenbergMarquardt")

      ! Active bound on the intercept of the line: a = 2
      line%lb = [2._pr, -10._pr]
      line%ub = [5._pr, 10._pr]
      x = [3._pr, 0._pr]
      call minimize(line, x, res, blm)
      call check_close(x, [2._pr, sum(line%t * (line%y - 2)) / sum(line%t**2)], 1e-8_pr, &
         "BoundedLM line with active bound")

      blm%max_iter = 2
      x = [3._pr, 0._pr]
      call minimize(line, x, res, blm)
      call check(res%status == STATUS_MAX_ITER, "BoundedLM honours max_iter")
   end subroutine bounded
end program test_least_squares
