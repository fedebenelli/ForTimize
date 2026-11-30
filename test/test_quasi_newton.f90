program test_quasi_newton
   !! BFGS, LBFGS and ConjugateGradient on the standard problems.
   use ForTimize, only: pr, Optimizer, OptimizeResult, BFGS, LBFGS, &
      ConjugateGradient, minimize, &
      STATUS_STOPPED_BY_USER, STATUS_INVALID_INPUT
   use test_problems, only: Sphere, Rosenbrock, Beale, ExpFit, expfit_problem, &
      expfit_xopt
   use testing, only: check, check_close, finish
   implicit none

   type(BFGS) :: bfgs_opt
   type(LBFGS) :: lbfgs_opt
   type(ConjugateGradient) :: cg_hz, cg_pr, cg_fr

   call suite(bfgs_opt, "BFGS")
   call suite(lbfgs_opt, "LBFGS")
   cg_pr%variant = "PR+"
   cg_fr%variant = "FR"
   call suite(cg_hz, "CG-HZ")
   call suite(cg_pr, "CG-PR+")
   call suite(cg_fr, "CG-FR")
   call cg_checks()
   call large_rosenbrock()
   call lbfgs_settings()
   call finish()

contains

   subroutine suite(opt, name)
      class(Optimizer), intent(in out) :: opt
      character(len=*), intent(in) :: name

      type(OptimizeResult) :: res
      type(Sphere) :: sph
      type(Rosenbrock) :: rosen
      type(Beale) :: bea
      type(ExpFit) :: fit
      real(pr) :: x5(5), x(2)

      x5 = [1._pr, -2._pr, 3._pr, -4._pr, 5._pr]
      call minimize(sph, x5, res, opt)
      call check(res%success, name//" sphere converged")
      call check_close(x5, [0._pr, 0._pr, 0._pr, 0._pr, 0._pr], 1e-6_pr, name//" sphere")
      call check(res%n_iter < 10, name//" sphere needs few iterations")

      x = [-1.2_pr, 1._pr]
      call minimize(rosen, x, res, opt)
      call check(res%success, name//" Rosenbrock converged")
      call check_close(x, [1._pr, 1._pr], 1e-5_pr, name//" Rosenbrock")
      call check(maxval(abs(res%grad)) <= 1e-4_pr, name//" Rosenbrock gradient at solution")

      rosen%analytic = .false.
      x = [-1.2_pr, 1._pr]
      call minimize(rosen, x, res, opt)
      call check(res%success, name//" Rosenbrock (FD gradient) converged")
      call check_close(x, [1._pr, 1._pr], 1e-5_pr, name//" Rosenbrock (FD gradient)")

      x = [1._pr, 1._pr]
      call minimize(bea, x, res, opt)
      call check(res%success, name//" Beale converged")
      call check_close(x, [3._pr, 0.5_pr], 1e-5_pr, name//" Beale")

      fit = expfit_problem()
      x = [1._pr, 0._pr]
      call minimize(fit, x, res, opt)
      call check(res%success, name//" least squares converged")
      call check_close(x, expfit_xopt, 1e-5_pr, name//" least squares fit")
   end subroutine suite

   subroutine large_rosenbrock()
      type(Rosenbrock) :: rosen
      type(OptimizeResult) :: res
      real(pr) :: x(100)

      x = -1
      x(::2) = -1.2_pr
      call minimize(rosen, x, res, lbfgs_opt)
      call check(res%success, "LBFGS 100-D Rosenbrock converged")
      call check_close(x, spread(1._pr, 1, 100), 1e-4_pr, "LBFGS 100-D Rosenbrock")

      x = -1
      x(::2) = -1.2_pr
      call minimize(rosen, x, res)
      call check(res%solver == "LBFGS", "default optimizer with gradient is LBFGS")
   end subroutine large_rosenbrock

   subroutine cg_checks()
      type(Rosenbrock) :: rosen
      type(OptimizeResult) :: res
      type(ConjugateGradient) :: opt
      real(pr) :: x(100)
      character(len=8) :: variants(3) = [character(len=8) :: "HZ", "PR+", "FR"]
      integer :: i

      opt%max_iter = 100000
      do i = 1, 3
         opt%variant = variants(i)
         x = -1
         x(::2) = -1.2_pr
         call minimize(rosen, x, res, opt)
         call check(res%success, "CG-" // trim(variants(i)) // " 100-D Rosenbrock converged")
         call check_close(x, spread(1._pr, 1, 100), 1e-4_pr, &
            "CG-" // trim(variants(i)) // " 100-D Rosenbrock")
         call check(res%solver == "ConjugateGradient(" // trim(variants(i)) // ")", &
            "CG-" // trim(variants(i)) // " name")
      end do

      opt%variant = "XY"
      call minimize(rosen, x, res, opt)
      call check(res%status == STATUS_INVALID_INPUT, "CG unknown variant")
   end subroutine cg_checks

   subroutine lbfgs_settings()
      type(Rosenbrock) :: rosen
      type(LBFGS) :: opt
      type(OptimizeResult) :: res
      real(pr) :: x(2)

      opt%memory = 1
      x = [-1.2_pr, 1._pr]
      call minimize(rosen, x, res, opt)
      call check_close(x, [1._pr, 1._pr], 1e-5_pr, "LBFGS with memory 1")

      opt%memory = 0
      x = [-1.2_pr, 1._pr]
      call minimize(rosen, x, res, opt)
      call check(res%status == STATUS_INVALID_INPUT, "LBFGS rejects memory 0")

      opt%memory = 5
      opt%max_iter = 3
      x = [-1.2_pr, 1._pr]
      call minimize(rosen, x, res, opt)
      call check(res%n_iter == 3 .and. .not. res%success, "LBFGS honours max_iter")
      call check(res%status /= STATUS_STOPPED_BY_USER, "status is not user stop")
   end subroutine lbfgs_settings
end program test_quasi_newton
