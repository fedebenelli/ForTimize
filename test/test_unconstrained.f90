program test_unconstrained
   !! NelderMead and GradientDescent on the standard problems.
   use ForTimize, only: pr, OptimizeResult, NelderMead, GradientDescent, &
      minimize, STATUS_CONVERGED
   use test_problems, only: Sphere, Rosenbrock, Beale, Himmelblau, ExpFit, &
      expfit_problem, expfit_xopt
   use testing, only: check, check_close, finish
   implicit none

   call nelder_mead()
   call gradient_descent()
   call finish()

contains

   subroutine nelder_mead()
      type(NelderMead) :: nm
      type(OptimizeResult) :: res
      type(Sphere) :: sph
      type(Rosenbrock) :: rosen
      type(Beale) :: bea
      type(Himmelblau) :: him
      type(ExpFit) :: fit
      real(pr) :: x3(3), x(2)

      x3 = [1._pr, -2._pr, 3._pr]
      call minimize(sph, x3, res, nm)
      call check(res%success, "NM sphere converged")
      call check_close(x3, [0._pr, 0._pr, 0._pr], 1e-4_pr, "NM sphere")

      x = [-1.2_pr, 1._pr]
      call minimize(rosen, x, res, nm)
      call check(res%success, "NM Rosenbrock converged")
      call check_close(x, [1._pr, 1._pr], 1e-3_pr, "NM Rosenbrock")
      call check_close(res%x, x, 0._pr, "res%x equals x")

      x = [1._pr, 1._pr]
      call minimize(bea, x, res, nm)
      call check_close(x, [3._pr, 0.5_pr], 1e-3_pr, "NM Beale")

      x = [0._pr, 0._pr]
      call minimize(him, x, res, nm)
      call check_close(res%f, 0._pr, 1e-8_pr, "NM Himmelblau reaches a minimum")

      fit = expfit_problem()
      x = [1._pr, 0._pr]
      call minimize(fit, x, res, nm)
      call check_close(x, expfit_xopt, 1e-3_pr, "NM least squares fit")
   end subroutine nelder_mead

   subroutine gradient_descent()
      type(GradientDescent) :: gd
      type(OptimizeResult) :: res
      type(Sphere) :: sph
      type(Rosenbrock) :: rosen
      real(pr) :: x3(3), x(2), f0

      x3 = [1._pr, -2._pr, 3._pr]
      call minimize(sph, x3, res, gd)
      call check(res%status == STATUS_CONVERGED, "GD sphere converged")
      call check_close(x3, [0._pr, 0._pr, 0._pr], 1e-6_pr, "GD sphere")
      call check(allocated(res%grad), "GD returns the gradient")
      call check(res%n_gevals > 0, "GD counts gradient evaluations")

      ! Finite-difference gradient on Rosenbrock: slow, but it must descend
      rosen%analytic = .false.
      x = [-1.2_pr, 1._pr]
      f0 = rosen%f(x)
      gd%max_iter = 200
      call minimize(rosen, x, res, gd)
      call check(res%f < f0, "GD with FD gradient decreases Rosenbrock")
      call check(res%n_iter == 200, "GD stops at max_iter")
   end subroutine gradient_descent
end program test_unconstrained
