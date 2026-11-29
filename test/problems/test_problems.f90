module test_problems
   !! Standard test problems with known solutions, shared by all tests.
   use ForTimize, only: pr, Problem, ConstrainedProblem, LeastSquaresProblem, &
      fd_gradient, fd_residuals_jacobian
   implicit none
   private

   public :: Sphere, Rosenbrock, Beale, Himmelblau, Rastrigin, Ackley
   public :: HS071, ExpFit, Quartic1D
   public :: rastrigin_problem, ackley_problem, hs071_problem, expfit_problem

   real(pr), public, parameter :: hs071_fopt = 17.0140173_pr
   real(pr), public, parameter :: hs071_xopt(4) = &
      [1._pr, 4.7429994_pr, 3.8211503_pr, 1.3794082_pr]
   real(pr), public, parameter :: quartic_xopt = 2.25_pr
   real(pr), public, parameter :: expfit_xopt(2) = [2._pr, -0.5_pr]

   ! ==========================================================================
   type, extends(Problem) :: Sphere
      !! f = sum(x**2), minimum 0 at x = 0. Analytic gradient.
   contains
      procedure :: f => sphere_f
      procedure :: grad => sphere_grad
      procedure :: has_gradient => sphere_has_gradient
   end type Sphere

   type, extends(Problem) :: Rosenbrock
      !! Generalized n-dimensional Rosenbrock. Minimum 0 at x = (1, ..., 1).
      !! Analytic gradient unless `analytic = .false.`
      logical :: analytic = .true.
   contains
      procedure :: f => rosenbrock_f
      procedure :: grad => rosenbrock_grad
      procedure :: has_gradient => rosenbrock_has_gradient
   end type Rosenbrock

   type, extends(Problem) :: Beale
      !! Minimum 0 at x = (3, 0.5).
   contains
      procedure :: f => beale_f
   end type Beale

   type, extends(Problem) :: Himmelblau
      !! Four minima with f = 0, e.g. (3, 2).
   contains
      procedure :: f => himmelblau_f
   end type Himmelblau

   type, extends(Problem) :: Rastrigin
      !! Highly multimodal. Global minimum 0 at x = 0, bounds [-5.12, 5.12].
   contains
      procedure :: f => rastrigin_f
   end type Rastrigin

   type, extends(Problem) :: Ackley
      !! Multimodal. Global minimum 0 at x = 0, bounds [-5, 5].
   contains
      procedure :: f => ackley_f
   end type Ackley

   type, extends(ConstrainedProblem) :: HS071
      !! Hock-Schittkowski problem 71.
      !! min x1 x4 (x1 + x2 + x3) + x3
      !! s.t. x1 x2 x3 x4 >= 25, sum(x**2) = 40, 1 <= x <= 5
   contains
      procedure :: f => hs071_f
      procedure :: eq => hs071_eq
      procedure :: ineq => hs071_ineq
   end type HS071

   type, extends(LeastSquaresProblem) :: ExpFit
      !! Fit y = a exp(b t) to exact data generated with a = 2, b = -0.5.
      real(pr), allocatable :: t(:), y(:)
      logical :: analytic = .true.
   contains
      procedure :: residuals => expfit_residuals
      procedure :: jacobian => expfit_jacobian
      procedure :: has_jacobian => expfit_has_jacobian
   end type ExpFit

   type, extends(Problem) :: Quartic1D
      !! f = x**4 - 3 x**3 + 2 on [0, 4], minimum at x = 9/4.
   contains
      procedure :: f => quartic_f
   end type Quartic1D

contains

   logical function sphere_has_gradient(self)
      class(Sphere), intent(in) :: self
      sphere_has_gradient = .true.
   end function sphere_has_gradient

   ! Sphere -------------------------------------------------------------------
   function sphere_f(self, x) result(fx)
      class(Sphere), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = sum(x**2)
   end function sphere_f

   subroutine sphere_grad(self, x, g)
      class(Sphere), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      g = 2 * x
   end subroutine sphere_grad

   ! Rosenbrock ---------------------------------------------------------------
   function rosenbrock_f(self, x) result(fx)
      class(Rosenbrock), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      integer :: n
      n = size(x)
      fx = sum((1 - x(:n - 1))**2 + 100 * (x(2:) - x(:n - 1)**2)**2)
   end function rosenbrock_f

   subroutine rosenbrock_grad(self, x, g)
      class(Rosenbrock), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      integer :: n
      if (.not. self%analytic) then
         call fd_gradient(self, x, g)
         return
      end if
      n = size(x)
      g = 0
      g(:n - 1) = -2 * (1 - x(:n - 1)) - 400 * x(:n - 1) * (x(2:) - x(:n - 1)**2)
      g(2:) = g(2:) + 200 * (x(2:) - x(:n - 1)**2)
   end subroutine rosenbrock_grad

   logical function rosenbrock_has_gradient(self)
      class(Rosenbrock), intent(in) :: self
      rosenbrock_has_gradient = self%analytic
   end function rosenbrock_has_gradient

   ! Beale, Himmelblau ----------------------------------------------------------
   function beale_f(self, x) result(fx)
      class(Beale), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = (1.5_pr - x(1) + x(1) * x(2))**2 &
         + (2.25_pr - x(1) + x(1) * x(2)**2)**2 &
         + (2.625_pr - x(1) + x(1) * x(2)**3)**2
   end function beale_f

   function himmelblau_f(self, x) result(fx)
      class(Himmelblau), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = (x(1)**2 + x(2) - 11)**2 + (x(1) + x(2)**2 - 7)**2
   end function himmelblau_f

   ! Rastrigin, Ackley ----------------------------------------------------------
   function rastrigin_problem(n) result(prob)
      integer, intent(in) :: n
      type(Rastrigin) :: prob
      integer :: i
      prob%lb = [(-5.12_pr, i = 1, n)]
      prob%ub = -prob%lb
   end function rastrigin_problem

   function rastrigin_f(self, x) result(fx)
      class(Rastrigin), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      real(pr), parameter :: pi = acos(-1._pr)
      fx = 10 * size(x) + sum(x**2 - 10 * cos(2 * pi * x))
   end function rastrigin_f

   function ackley_problem(n) result(prob)
      integer, intent(in) :: n
      type(Ackley) :: prob
      integer :: i
      prob%lb = [(-5._pr, i = 1, n)]
      prob%ub = -prob%lb
   end function ackley_problem

   function ackley_f(self, x) result(fx)
      class(Ackley), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      real(pr), parameter :: pi = acos(-1._pr)
      integer :: n
      n = size(x)
      fx = -20 * exp(-0.2_pr * sqrt(sum(x**2) / n)) &
         - exp(sum(cos(2 * pi * x)) / n) + 20 + exp(1._pr)
   end function ackley_f

   ! HS071 --------------------------------------------------------------------
   function hs071_problem() result(prob)
      type(HS071) :: prob
      prob%n_eq = 1
      prob%n_ineq = 1
      prob%lb = [1, 1, 1, 1]
      prob%ub = [5, 5, 5, 5]
   end function hs071_problem

   function hs071_f(self, x) result(fx)
      class(HS071), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = x(1) * x(4) * (x(1) + x(2) + x(3)) + x(3)
   end function hs071_f

   subroutine hs071_eq(self, x, h)
      class(HS071), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: h(:)
      h(1) = sum(x**2) - 40
   end subroutine hs071_eq

   subroutine hs071_ineq(self, x, g)
      class(HS071), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      g(1) = 25 - product(x)
   end subroutine hs071_ineq

   ! ExpFit -------------------------------------------------------------------
   function expfit_problem() result(prob)
      type(ExpFit) :: prob
      integer :: i
      prob%t = [(0.5_pr * i, i = 0, 9)]
      prob%y = expfit_xopt(1) * exp(expfit_xopt(2) * prob%t)
      prob%m = size(prob%t)
   end function expfit_problem

   subroutine expfit_residuals(self, x, r)
      class(ExpFit), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: r(:)
      r = x(1) * exp(x(2) * self%t) - self%y
   end subroutine expfit_residuals

   subroutine expfit_jacobian(self, x, jac)
      class(ExpFit), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: jac(:, :)
      if (.not. self%analytic) then
         call fd_residuals_jacobian(self, x, jac)
         return
      end if
      jac(:, 1) = exp(x(2) * self%t)
      jac(:, 2) = x(1) * self%t * exp(x(2) * self%t)
   end subroutine expfit_jacobian

   logical function expfit_has_jacobian(self)
      class(ExpFit), intent(in) :: self
      expfit_has_jacobian = self%analytic
   end function expfit_has_jacobian

   ! Quartic1D ------------------------------------------------------------------
   function quartic_f(self, x) result(fx)
      class(Quartic1D), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = x(1)**4 - 3 * x(1)**3 + 2
   end function quartic_f
end module test_problems
