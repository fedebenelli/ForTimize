module ForTimize__problem
   !! Problem definitions.
   !!
   !! Every optimization problem is a derived type that extends one of the
   !! abstract types in this module:
   !!
   !! - `Problem`: minimize \( f(x) \), optionally inside bounds
   !!   `lb <= x <= ub`.
   !! - `ConstrainedProblem`: also has equality constraints \( h(x) = 0 \)
   !!   and inequality constraints \( g(x) \le 0 \).
   !! - `LeastSquaresProblem`: minimize \( \frac{1}{2} \|r(x)\|^2 \) given the
   !!   residual vector \( r(x) \).
   !!
   !! Any data the objective needs (measurements, model parameters, ...) are
   !! components of the user's type, so they are available, type-safe, as
   !! `self%...` inside the procedures.
   !!
   !! Derivatives that are not overridden are computed by finite differences.
   use ForTimize__constants, only: pr
   use ForTimize__finite_diff, only: fd_steps
   implicit none
   private

   public :: Problem, ConstrainedProblem, LeastSquaresProblem
   public :: fd_gradient, fd_eq_jacobian, fd_ineq_jacobian, fd_residuals_jacobian

   type, abstract :: Problem
      !! Base problem: minimize \( f(x) \).
      !!
      !! Extend it and implement `f`. Optionally override `grad` (together
      !! with `has_gradient`), `fg` to compute both at once, and `monitor`
      !! to follow or stop the optimization.
      real(pr), allocatable :: lb(:)
         !! Lower bounds of the variables (optional, set with `ub`)
      real(pr), allocatable :: ub(:)
         !! Upper bounds of the variables (optional, set with `lb`)
   contains
      procedure(objective_interface), deferred :: f
      procedure :: grad => fd_gradient
      procedure :: fg => problem_fg
      procedure :: has_gradient => problem_has_gradient
      procedure :: has_bounds => problem_has_bounds
      procedure :: monitor => problem_monitor
   end type Problem

   abstract interface
      function objective_interface(self, x) result(fx)
         !! Objective function \( f(x) \).
         import Problem, pr
         class(Problem), intent(in out) :: self
         real(pr), intent(in) :: x(:)
         real(pr) :: fx
      end function objective_interface
   end interface

   type, abstract, extends(Problem) :: ConstrainedProblem
      !! Problem with nonlinear constraints
      !! \( h(x) = 0 \) (`eq`) and \( g(x) \le 0 \) (`ineq`).
      !!
      !! Set `n_eq` and `n_ineq` and override the matching procedures.
      integer :: n_eq = 0 !! Number of equality constraints
      integer :: n_ineq = 0 !! Number of inequality constraints
   contains
      procedure :: eq => cp_eq
      procedure :: ineq => cp_ineq
      procedure :: eq_jac => fd_eq_jacobian
      procedure :: ineq_jac => fd_ineq_jacobian
      procedure :: has_constraint_jacobians => cp_has_constraint_jacobians
      procedure :: n_constraints => cp_n_constraints
   end type ConstrainedProblem

   type, abstract, extends(Problem) :: LeastSquaresProblem
      !! Nonlinear least squares: minimize \( \frac{1}{2} \|r(x)\|^2 \).
      !!
      !! Set `m` (number of residuals) and implement `residuals`. Optionally
      !! override `jacobian` together with `has_jacobian`. `f` and `grad` are
      !! derived from the residuals.
      integer :: m = 0 !! Number of residuals
   contains
      procedure(residuals_interface), deferred :: residuals
      procedure :: jacobian => fd_residuals_jacobian
      procedure :: has_jacobian => ls_has_jacobian
      procedure :: f => ls_f
      procedure :: grad => ls_grad
      procedure :: has_gradient => ls_has_gradient
   end type LeastSquaresProblem

   abstract interface
      subroutine residuals_interface(self, x, r)
         !! Residual vector \( r(x) \), of size `m`.
         import LeastSquaresProblem, pr
         class(LeastSquaresProblem), intent(in out) :: self
         real(pr), intent(in) :: x(:)
         real(pr), intent(out) :: r(:)
      end subroutine residuals_interface
   end interface

   integer, parameter :: FD_EQ = 1, FD_INEQ = 2, FD_RESIDUALS = 3

contains

   ! ==========================================================================
   ! Problem
   ! --------------------------------------------------------------------------
   subroutine fd_gradient(self, x, g)
      !! Finite-difference gradient of `f` (central, one-sided next to
      !! bounds). Default implementation of `Problem%grad`; it can also be
      !! called directly, e.g. to check an analytic gradient.
      class(Problem), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)

      real(pr) :: xh(size(x)), hp, hm, fp, fm, f0
      logical :: have_f0
      integer :: i

      xh = x
      have_f0 = .false.
      do i = 1, size(x)
         call steps(self, x, i, hp, hm)
         if (hp > 0) then
            xh(i) = x(i) + hp
            fp = self%f(xh)
         else
            call base_value(fp)
         end if
         if (hm > 0) then
            xh(i) = x(i) - hm
            fm = self%f(xh)
         else
            call base_value(fm)
         end if
         xh(i) = x(i)
         g(i) = (fp - fm) / (hp + hm)
      end do
   contains
      subroutine base_value(fx)
         real(pr), intent(out) :: fx
         if (.not. have_f0) then
            f0 = self%f(x)
            have_f0 = .true.
         end if
         fx = f0
      end subroutine base_value
   end subroutine fd_gradient

   subroutine problem_fg(self, x, f, g)
      !! Objective and gradient together. Override it when both can be
      !! computed more cheaply at once.
      class(Problem), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: f
      real(pr), intent(out) :: g(:)
      f = self%f(x)
      call self%grad(x, g)
   end subroutine problem_fg

   logical function problem_has_gradient(self)
      !! `.true.` if `grad` is analytic. Override it when you override `grad`.
      class(Problem), intent(in) :: self
      problem_has_gradient = .false.
   end function problem_has_gradient

   logical function problem_has_bounds(self)
      !! `.true.` if both `lb` and `ub` are set.
      class(Problem), intent(in) :: self
      problem_has_bounds = allocated(self%lb) .and. allocated(self%ub)
   end function problem_has_bounds

   logical function problem_monitor(self, iter, x, fx) result(stop)
      !! Called once per iteration with the current best point.
      !! Return `.true.` to stop the optimization. Default: do nothing.
      class(Problem), intent(in out) :: self
      integer, intent(in) :: iter !! Iteration number
      real(pr), intent(in) :: x(:) !! Current best point
      real(pr), intent(in) :: fx !! Objective value at `x`
      stop = .false.
   end function problem_monitor

   subroutine steps(self, x, i, hp, hm)
      class(Problem), intent(in) :: self
      real(pr), intent(in) :: x(:)
      integer, intent(in) :: i
      real(pr), intent(out) :: hp, hm
      if (self%has_bounds()) then
         call fd_steps(x(i), hp, hm, self%lb(i), self%ub(i))
      else
         call fd_steps(x(i), hp, hm)
      end if
   end subroutine steps

   subroutine fd_vector_jacobian(self, which, x, m, jac)
      !! Finite-difference Jacobian `jac(m, n)` of a vector function of
      !! the problem (constraints or residuals).
      class(Problem), intent(in out) :: self
      integer, intent(in) :: which
      real(pr), intent(in) :: x(:)
      integer, intent(in) :: m
      real(pr), intent(out) :: jac(:, :)

      real(pr) :: xh(size(x)), rp(m), rm(m), r0(m), hp, hm
      logical :: have_r0
      integer :: i

      xh = x
      have_r0 = .false.
      do i = 1, size(x)
         call steps(self, x, i, hp, hm)
         if (hp > 0) then
            xh(i) = x(i) + hp
            call eval(xh, rp)
         else
            call base_value(rp)
         end if
         if (hm > 0) then
            xh(i) = x(i) - hm
            call eval(xh, rm)
         else
            call base_value(rm)
         end if
         xh(i) = x(i)
         jac(:, i) = (rp - rm) / (hp + hm)
      end do
   contains
      subroutine base_value(r)
         real(pr), intent(out) :: r(:)
         if (.not. have_r0) then
            call eval(x, r0)
            have_r0 = .true.
         end if
         r = r0
      end subroutine base_value

      subroutine eval(xx, r)
         real(pr), intent(in) :: xx(:)
         real(pr), intent(out) :: r(:)
         select type (self)
          class is (ConstrainedProblem)
            if (which == FD_EQ) call self%eq(xx, r)
            if (which == FD_INEQ) call self%ineq(xx, r)
          class is (LeastSquaresProblem)
            call self%residuals(xx, r)
         end select
      end subroutine eval
   end subroutine fd_vector_jacobian

   ! ==========================================================================
   ! ConstrainedProblem
   ! --------------------------------------------------------------------------
   subroutine cp_eq(self, x, h)
      !! Equality constraints \( h(x) = 0 \), size `n_eq`.
      class(ConstrainedProblem), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: h(:)
      if (self%n_eq > 0) error stop "ForTimize: n_eq > 0 but `eq` is not overridden"
      h = 0
   end subroutine cp_eq

   subroutine cp_ineq(self, x, g)
      !! Inequality constraints \( g(x) \le 0 \), size `n_ineq`.
      class(ConstrainedProblem), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      if (self%n_ineq > 0) error stop "ForTimize: n_ineq > 0 but `ineq` is not overridden"
      g = 0
   end subroutine cp_ineq

   subroutine fd_eq_jacobian(self, x, jac)
      !! Finite-difference Jacobian of the equality constraints,
      !! `jac(n_eq, n)`. Default implementation of `eq_jac`.
      class(ConstrainedProblem), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: jac(:, :)
      call fd_vector_jacobian(self, FD_EQ, x, self%n_eq, jac)
   end subroutine fd_eq_jacobian

   subroutine fd_ineq_jacobian(self, x, jac)
      !! Finite-difference Jacobian of the inequality constraints,
      !! `jac(n_ineq, n)`. Default implementation of `ineq_jac`.
      class(ConstrainedProblem), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: jac(:, :)
      call fd_vector_jacobian(self, FD_INEQ, x, self%n_ineq, jac)
   end subroutine fd_ineq_jacobian

   logical function cp_has_constraint_jacobians(self)
      !! `.true.` if `eq_jac` and `ineq_jac` are analytic.
      class(ConstrainedProblem), intent(in) :: self
      cp_has_constraint_jacobians = .false.
   end function cp_has_constraint_jacobians

   integer function cp_n_constraints(self)
      !! Total number of constraints.
      class(ConstrainedProblem), intent(in) :: self
      cp_n_constraints = self%n_eq + self%n_ineq
   end function cp_n_constraints

   ! ==========================================================================
   ! LeastSquaresProblem
   ! --------------------------------------------------------------------------
   subroutine fd_residuals_jacobian(self, x, jac)
      !! Finite-difference Jacobian of the residuals, `jac(m, n)`.
      !! Default implementation of `LeastSquaresProblem%jacobian`.
      class(LeastSquaresProblem), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: jac(:, :)
      call fd_vector_jacobian(self, FD_RESIDUALS, x, self%m, jac)
   end subroutine fd_residuals_jacobian

   logical function ls_has_jacobian(self)
      !! `.true.` if `jacobian` is analytic.
      class(LeastSquaresProblem), intent(in) :: self
      ls_has_jacobian = .false.
   end function ls_has_jacobian

   function ls_f(self, x) result(fx)
      !! \( f(x) = \frac{1}{2} \|r(x)\|^2 \)
      class(LeastSquaresProblem), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      real(pr) :: r(self%m)
      call self%residuals(x, r)
      fx = 0.5_pr * sum(r**2)
   end function ls_f

   subroutine ls_grad(self, x, g)
      !! \( \nabla f = J^T r \)
      class(LeastSquaresProblem), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      real(pr) :: r(self%m), jac(self%m, size(x))
      call self%residuals(x, r)
      call self%jacobian(x, jac)
      g = matmul(r, jac)
   end subroutine ls_grad

   logical function ls_has_gradient(self)
      class(LeastSquaresProblem), intent(in) :: self
      ls_has_gradient = self%has_jacobian()
   end function ls_has_gradient
end module ForTimize__problem
