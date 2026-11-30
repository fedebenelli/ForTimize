program test_bounded
   !! LBFGSB on bound-constrained problems.
   use ForTimize, only: pr, OptimizeResult, LBFGSB, minimize, &
      STATUS_STOPPED_BY_USER, STATUS_MAX_ITER, STATUS_INVALID_INPUT
   use test_problems, only: Sphere, Rosenbrock, Beale
   use testing, only: check, check_close, finish
   implicit none

   call active_bounds()
   call inactive_bounds()
   call one_sided_bounds()
   call limits()
   call finish()

contains

   subroutine active_bounds()
      type(Sphere) :: sph
      type(LBFGSB) :: opt
      type(OptimizeResult) :: res
      real(pr) :: x(3)

      sph%lb = [1._pr, -1._pr, -5._pr]
      sph%ub = [3._pr, 1._pr, -2._pr]
      x = [2._pr, 0.5_pr, -3._pr]
      call minimize(sph, x, res, opt)
      call check(res%success, "LBFGSB sphere with active bounds converged")
      call check_close(x, [1._pr, 0._pr, -2._pr], 1e-8_pr, "LBFGSB sphere with active bounds")

      x = [10._pr, 10._pr, 10._pr]
      call minimize(sph, x, res, opt)
      call check_close(x, [1._pr, 0._pr, -2._pr], 1e-8_pr, "LBFGSB from a point outside the bounds")
   end subroutine active_bounds

   subroutine inactive_bounds()
      type(Rosenbrock) :: rosen
      type(Beale) :: bea
      type(LBFGSB) :: opt
      type(OptimizeResult) :: res
      real(pr) :: x(2)

      rosen%lb = [-2._pr, -2._pr]
      rosen%ub = [2._pr, 2._pr]
      x = [-1.2_pr, 1._pr]
      call minimize(rosen, x, res, opt)
      call check(res%success, "LBFGSB Rosenbrock converged")
      call check_close(x, [1._pr, 1._pr], 1e-4_pr, "LBFGSB Rosenbrock, inactive bounds")

      ! Unbounded problem, finite-difference gradient
      x = [1._pr, 1._pr]
      call minimize(bea, x, res, opt)
      call check(res%success, "LBFGSB unbounded Beale converged")
      call check_close(x, [3._pr, 0.5_pr], 1e-4_pr, "LBFGSB unbounded Beale (FD gradient)")

      x = [-1.2_pr, 1._pr]
      call minimize(rosen, x, res)
      call check(res%solver == "LBFGSB", "default optimizer with bounds is LBFGSB")
   end subroutine inactive_bounds

   subroutine one_sided_bounds()
      !! x1 <= 0.5 only: the minimum is at x = (0.5, 0.25)
      type(Rosenbrock) :: rosen
      type(LBFGSB) :: opt
      type(OptimizeResult) :: res
      real(pr) :: x(2)

      rosen%lb = [-huge(1._pr), -huge(1._pr)]
      rosen%ub = [0.5_pr, huge(1._pr)]
      x = [-1.2_pr, 1._pr]
      call minimize(rosen, x, res, opt)
      call check(res%success, "LBFGSB one-sided bound converged")
      call check_close(x, [0.5_pr, 0.25_pr], 1e-5_pr, "LBFGSB one-sided bound")
   end subroutine one_sided_bounds

   subroutine limits()
      type(Rosenbrock) :: rosen
      type(LBFGSB) :: opt
      type(OptimizeResult) :: res
      real(pr) :: x(2)

      opt%max_iter = 3
      x = [-1.2_pr, 1._pr]
      call minimize(rosen, x, res, opt)
      call check(res%status == STATUS_MAX_ITER .and. res%n_iter == 3, "LBFGSB honours max_iter")
      call check_close(res%f, rosen%f(x), 0._pr, "LBFGSB res%f is f(x)")

      opt%memory = 0
      call minimize(rosen, x, res, opt)
      call check(res%status == STATUS_INVALID_INPUT, "LBFGSB rejects memory 0")
      call check(res%status /= STATUS_STOPPED_BY_USER, "LBFGSB status")
   end subroutine limits
end program test_bounded
