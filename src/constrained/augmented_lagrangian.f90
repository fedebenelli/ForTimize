module ForTimize__constrained_augmented_lagrangian
   !! Augmented Lagrangian method for nonlinear constraints.
   !!
   !! Reference: E. G. Birgin and J. M. Martínez, Practical Augmented
   !! Lagrangian Methods for Constrained Optimization, SIAM (2014).
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_INVALID_INPUT
   use ForTimize__problem, only: Problem
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use ForTimize__bounded_lbfgsb, only: LBFGSB
   implicit none
   private

   public :: AugmentedLagrangian

   type, extends(Optimizer) :: AugmentedLagrangian
      !! Minimizes the augmented Lagrangian
      !! \[ L(x) = f(x) + \sum_i \left(\lambda_i h_i + \tfrac{\rho}{2} h_i^2\right)
      !!    + \tfrac{1}{2\rho} \sum_j \left(\max(0, \mu_j + \rho g_j)^2 - \mu_j^2\right) \]
      !! with the bounds kept explicitly, using `local` (`LBFGSB` by
      !! default), then updates the multipliers \(\lambda, \mu\). The penalty
      !! \(\rho\) is multiplied by `penalty_increase` when the infeasibility
      !! does not decrease to `decrease_ratio` times its previous value.
      !!
      !! Each inner problem is cheap in memory (no dense matrices with
      !! `LBFGSB`), so this is the method for constrained problems that are
      !! too large for `SLSQP`. One iteration is one multiplier update.
      !! Converges when the infeasibility is at most `ctol` and the inner
      !! solver converged.
      class(Optimizer), allocatable :: local
         !! Optimizer of the subproblems; must support bounds if the problem
         !! has them. If not allocated, `LBFGSB` with `ftol = 1e-15` and
         !! `gtol = gtol / 100`.
      real(pr) :: ctol = 1e-8_pr !! Tolerance on the constraint violation
      real(pr) :: penalty = 10 !! Initial penalty \(\rho\)
      real(pr) :: penalty_increase = 10
      real(pr) :: decrease_ratio = 0.5_pr
      real(pr) :: multiplier_bound = 1e20_pr
         !! Safeguard: multipliers are kept in `[-bound, bound]`
   contains
      procedure :: solve => al_solve
      procedure :: capabilities => al_capabilities
      procedure :: name => al_name
   end type AugmentedLagrangian

   type, extends(Problem) :: Subproblem
      !! Augmented Lagrangian of the user's problem, evaluated through the
      !! outer evaluator (so all evaluations are counted once).
      type(Evaluator) :: ev
      integer :: n_eq = 0, n_ineq = 0
      real(pr), allocatable :: lambda(:), mu(:)
      real(pr) :: rho = 10
   contains
      procedure :: f => sub_f
      procedure :: grad => sub_grad
      procedure :: fg => sub_fg
      procedure :: has_gradient => sub_has_gradient
   end type Subproblem

contains

   function al_name(self) result(name)
      class(AugmentedLagrangian), intent(in) :: self
      character(len=:), allocatable :: name
      name = "AugmentedLagrangian"
      if (allocated(self%local)) name = name // "(" // self%local%name() // ")"
   end function al_name

   function al_capabilities(self) result(caps)
      class(AugmentedLagrangian), intent(in) :: self
      type(Capabilities) :: caps
      if (allocated(self%local)) then
         caps = self%local%capabilities()
      else
         caps%uses_gradient = .true.
         caps%bounds = .true.
      end if
      caps%constraints = .true.
      caps%least_squares_only = .false.
   end function al_capabilities

   recursive subroutine al_solve(self, ev, x, res)
      class(AugmentedLagrangian), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(Subproblem) :: sub
      class(Optimizer), allocatable :: loc
      type(OptimizeResult) :: r
      real(pr), allocatable :: h(:), g(:)
      real(pr) :: viol, viol_prev
      integer :: iter, n_eq, n_ineq
      logical :: inner_ok

      n_eq = 0
      n_ineq = 0
      if (associated(ev%cp)) then
         n_eq = ev%cp%n_eq
         n_ineq = ev%cp%n_ineq
      end if
      allocate (h(n_eq), g(n_ineq))

      if (allocated(self%local)) then
         allocate (loc, source=self%local)
      else
         ! Subproblems must be solved accurately for accurate multipliers
         allocate (LBFGSB :: loc)
         loc%ftol = 1e-15_pr
         loc%gtol = 1e-2_pr * self%gtol
      end if

      sub%n_eq = n_eq
      sub%n_ineq = n_ineq
      allocate (sub%lambda(n_eq), sub%mu(n_ineq))
      sub%lambda = 0
      sub%mu = 0
      sub%rho = self%penalty
      if (ev%prob%has_bounds()) then
         sub%lb = ev%prob%lb
         sub%ub = ev%prob%ub
      end if

      viol_prev = huge(1._pr)
      res%status = STATUS_MAX_ITER
      do iter = 1, self%max_iter
         if (ev%exhausted()) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if

         ! Minimize the augmented Lagrangian with fixed multipliers
         sub%ev = ev
         loc%max_fevals = ev%max_fevals - ev%n_fevals
         if (allocated(self%local)) loc%max_fevals = min(loc%max_fevals, self%local%max_fevals)
         call loc%minimize(sub, x, r, monitor=.false.)
         ev = sub%ev
         if (r%status == STATUS_INVALID_INPUT) then
            res%status = STATUS_INVALID_INPUT
            res%message = "AugmentedLagrangian: " // r%message
            return
         end if
         inner_ok = r%success

         ! Update the multipliers
         call ev%constraints(x, h, g)
         viol = 0
         if (n_eq > 0) viol = maxval(abs(h))
         if (n_ineq > 0) viol = max(viol, maxval(max(g, -sub%mu / sub%rho)))
         sub%lambda = min(self%multiplier_bound, max(-self%multiplier_bound, &
            sub%lambda + sub%rho * h))
         sub%mu = min(self%multiplier_bound, max(0._pr, sub%mu + sub%rho * g))

         res%n_iter = iter
         if (ev%report(iter, x, r%f)) then
            res%status = STATUS_STOPPED_BY_USER
            exit
         end if
         if (viol <= self%ctol .and. inner_ok) then
            res%status = STATUS_CONVERGED
            exit
         end if
         if (r%status == STATUS_MAX_FEVALS) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if
         if (viol > self%decrease_ratio * viol_prev) &
            sub%rho = sub%rho * self%penalty_increase
         viol_prev = viol
      end do

      ! The point returned by the inner solver; its value is evaluated once
      ! more because the inner result holds the augmented Lagrangian
      res%f = ev%f(x)
   end subroutine al_solve

   recursive function sub_f(self, x) result(fx)
      class(Subproblem), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      real(pr) :: h(self%n_eq), g(self%n_ineq)
      fx = self%ev%f(x)
      call self%ev%constraints(x, h, g)
      fx = fx + penalty_terms(self, h, g)
   end function sub_f

   recursive subroutine sub_grad(self, x, g)
      class(Subproblem), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      real(pr) :: fx
      call sub_fg(self, x, fx, g)
   end subroutine sub_grad

   recursive subroutine sub_fg(self, x, f, g)
      class(Subproblem), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: f
      real(pr), intent(out) :: g(:)
      real(pr) :: h(self%n_eq), c(self%n_ineq)
      real(pr) :: jh(self%n_eq, size(x)), jc(self%n_ineq, size(x))
      call self%ev%fg(x, f, g)
      call self%ev%constraints(x, h, c)
      call self%ev%constraint_jacobians(x, jh, jc)
      f = f + penalty_terms(self, h, c)
      if (self%n_eq > 0) g = g + matmul(self%lambda + self%rho * h, jh)
      if (self%n_ineq > 0) g = g + matmul(max(0._pr, self%mu + self%rho * c), jc)
   end subroutine sub_fg

   logical function sub_has_gradient(self)
      class(Subproblem), intent(in) :: self
      sub_has_gradient = .true.
   end function sub_has_gradient

   pure real(pr) function penalty_terms(self, h, g) result(p)
      type(Subproblem), intent(in) :: self
      real(pr), intent(in) :: h(:), g(:)
      p = sum(self%lambda * h + 0.5_pr * self%rho * h**2) &
         + sum(max(0._pr, self%mu + self%rho * g)**2 - self%mu**2) / (2 * self%rho)
   end function penalty_terms
end module ForTimize__constrained_augmented_lagrangian
