program test_derivatives
   !! Finite-difference defaults against analytic derivatives.
   use ForTimize, only: pr
   use test_problems, only: Rosenbrock, ExpFit, expfit_problem, HS071, hs071_problem
   use testing, only: check, check_close, finish
   implicit none

   call rosenbrock_gradient()
   call least_squares()
   call bounded_gradient()
   call constraint_jacobians()
   call finish()

contains

   subroutine rosenbrock_gradient()
      type(Rosenbrock) :: exact, fd
      real(pr) :: x(2), g_exact(2), g_fd(2), f

      fd%analytic = .false.
      x = [-1.2_pr, 1._pr]
      call exact%grad(x, g_exact)
      call fd%grad(x, g_fd)
      call check_close(g_fd, g_exact, 1e-6_pr * maxval(abs(g_exact)), "FD gradient of Rosenbrock")

      call exact%fg(x, f, g_fd)
      call check_close(f, exact%f(x), 0._pr, "fg returns f")
      call check(.not. fd%has_gradient() .and. exact%has_gradient(), "has_gradient")
   end subroutine rosenbrock_gradient

   subroutine least_squares()
      type(ExpFit) :: exact, fd
      real(pr) :: x(2), r(10), jac_exact(10, 2), jac_fd(10, 2), g(2)

      exact = expfit_problem()
      fd = expfit_problem()
      fd%analytic = .false.
      x = [1._pr, -0.2_pr]

      call exact%jacobian(x, jac_exact)
      call fd%jacobian(x, jac_fd)
      call check_close(reshape(jac_fd, [20]), reshape(jac_exact, [20]), 1e-7_pr, &
         "FD Jacobian of the residuals")

      call exact%residuals(x, r)
      call check_close(exact%f(x), 0.5_pr * sum(r**2), 1e-14_pr, "LS f = ||r||^2 / 2")
      call exact%grad(x, g)
      call check_close(g, matmul(r, jac_exact), 1e-12_pr, "LS gradient = J^T r")
      call check(exact%has_gradient() .and. .not. fd%has_gradient(), "LS has_gradient")
   end subroutine least_squares

   subroutine bounded_gradient()
      !! At an active bound the FD gradient must not evaluate outside it.
      type(Rosenbrock) :: fd
      real(pr) :: x(2), g(2), g_exact(2)
      type(Rosenbrock) :: exact

      fd%analytic = .false.
      fd%lb = [0._pr, 0._pr]
      fd%ub = [2._pr, 2._pr]
      x = [0._pr, 2._pr]
      call fd%grad(x, g)
      call exact%grad(x, g_exact)
      call check_close(g, g_exact, 1e-3_pr, "one-sided FD gradient at the bounds")
   end subroutine bounded_gradient

   subroutine constraint_jacobians()
      type(HS071) :: prob
      real(pr) :: x(4), jeq(1, 4), jineq(1, 4)

      prob = hs071_problem()
      x = [1._pr, 5._pr, 5._pr, 1._pr]
      call prob%eq_jac(x, jeq)
      call prob%ineq_jac(x, jineq)
      call check_close(jeq(1, :), 2 * x, 1e-6_pr, "FD Jacobian of eq constraints")
      call check_close(jineq(1, :), -product(x) / x, 1e-6_pr, "FD Jacobian of ineq constraints")
   end subroutine constraint_jacobians
end program test_derivatives
