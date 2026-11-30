module ForTimize
   !! # ForTimize: a Fortran optimization library
   !!
   !! One API for many optimization algorithms. Define the problem once by
   !! extending `Problem` (or `ConstrainedProblem` / `LeastSquaresProblem`)
   !! and solve it with any optimizer that supports it.
   !!
   !! ```fortran
   !! module my_problem
   !!    use ForTimize, only: pr, Problem
   !!    implicit none
   !!    type, extends(Problem) :: Rosenbrock
   !!       real(pr) :: a = 1, b = 100
   !!    contains
   !!       procedure :: f
   !!    end type
   !! contains
   !!    function f(self, x) result(fx)
   !!       class(Rosenbrock), intent(in out) :: self
   !!       real(pr), intent(in) :: x(:)
   !!       real(pr) :: fx
   !!       fx = (self%a - x(1))**2 + self%b * (x(2) - x(1)**2)**2
   !!    end function
   !! end module
   !!
   !! program main
   !!    use ForTimize, only: pr, minimize, OptimizeResult, NelderMead
   !!    use my_problem, only: Rosenbrock
   !!    type(Rosenbrock) :: prob
   !!    type(NelderMead) :: nm
   !!    type(OptimizeResult) :: res
   !!    real(pr) :: x(2)
   !!
   !!    x = [-1.2_pr, 1._pr]
   !!    call minimize(prob, x, res)          ! default optimizer
   !!
   !!    x = [-1.2_pr, 1._pr]
   !!    nm%ftol = 1e-10_pr
   !!    call minimize(prob, x, res, nm)      ! chosen optimizer
   !!    call res%print()
   !! end program
   !! ```
   use ForTimize__constants, only: pr
   use ForTimize__status
   use ForTimize__problem, only: Problem, ConstrainedProblem, LeastSquaresProblem, &
      fd_gradient, fd_eq_jacobian, fd_ineq_jacobian, fd_residuals_jacobian
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__random, only: RandomStream
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use ForTimize__minimize, only: minimize, default_optimizer
   use ForTimize__unconstrained
   use ForTimize__scalar
   use ForTimize__bounded
   use ForTimize__constrained
   use ForTimize__least_squares
   use ForTimize__derivative_free
   use ForTimize__global
   implicit none
end module ForTimize
