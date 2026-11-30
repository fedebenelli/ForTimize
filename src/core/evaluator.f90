module ForTimize__evaluator
   !! Wrapper around a `Problem` used by the optimizers.
   !!
   !! Optimizers evaluate the problem only through an `Evaluator`. It counts
   !! evaluations, enforces the evaluation budget and forwards the
   !! per-iteration `monitor` call. Each call to `minimize` creates its own
   !! evaluator, so optimizers have no global state and are reentrant.
   use ForTimize__constants, only: pr
   use ForTimize__problem, only: Problem, ConstrainedProblem, LeastSquaresProblem
   implicit none
   private

   public :: Evaluator

   type :: Evaluator
      class(Problem), pointer :: prob => null() !! Problem being optimized
      class(LeastSquaresProblem), pointer :: ls => null()
         !! Same problem, if it is a `LeastSquaresProblem`
      class(ConstrainedProblem), pointer :: cp => null()
         !! Same problem, if it is a `ConstrainedProblem`
      integer :: n_fevals = 0
         !! Objective evaluations requested by the optimizer
      integer :: n_gevals = 0
         !! Gradient evaluations requested by the optimizer (finite-difference
         !! gradients count as one gradient evaluation)
      integer :: max_fevals = huge(1) !! Evaluation budget
      logical :: stop_requested = .false. !! The monitor asked to stop
      logical :: use_monitor = .true.
         !! Forward iterations to `Problem%monitor` (disabled for the inner
         !! runs of a global optimizer)
   contains
      procedure :: init => ev_init
      procedure :: f => ev_f
      procedure :: grad => ev_grad
      procedure :: fg => ev_fg
      procedure :: residuals => ev_residuals
      procedure :: jacobian => ev_jacobian
      procedure :: constraints => ev_constraints
      procedure :: constraint_jacobians => ev_constraint_jacobians
      procedure :: report => ev_report
      procedure :: exhausted => ev_exhausted
   end type Evaluator

contains

   subroutine ev_init(self, prob, max_fevals, use_monitor)
      class(Evaluator), intent(out) :: self
      class(Problem), target, intent(in out) :: prob
      integer, intent(in) :: max_fevals
      logical, optional, intent(in) :: use_monitor
      self%prob => prob
      self%max_fevals = max_fevals
      if (present(use_monitor)) self%use_monitor = use_monitor
      select type (prob)
       class is (LeastSquaresProblem)
         self%ls => prob
       class is (ConstrainedProblem)
         self%cp => prob
      end select
   end subroutine ev_init

   recursive function ev_f(self, x) result(fx)
      class(Evaluator), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      self%n_fevals = self%n_fevals + 1
      fx = self%prob%f(x)
   end function ev_f

   recursive subroutine ev_grad(self, x, g)
      class(Evaluator), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: g(:)
      self%n_gevals = self%n_gevals + 1
      call self%prob%grad(x, g)
   end subroutine ev_grad

   recursive subroutine ev_fg(self, x, f, g)
      class(Evaluator), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: f
      real(pr), intent(out) :: g(:)
      self%n_fevals = self%n_fevals + 1
      self%n_gevals = self%n_gevals + 1
      call self%prob%fg(x, f, g)
   end subroutine ev_fg

   recursive subroutine ev_residuals(self, x, r)
      !! Residuals of a `LeastSquaresProblem` (counted as an objective
      !! evaluation).
      class(Evaluator), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: r(:)
      self%n_fevals = self%n_fevals + 1
      call self%ls%residuals(x, r)
   end subroutine ev_residuals

   recursive subroutine ev_jacobian(self, x, jac)
      !! Jacobian of the residuals (counted as a gradient evaluation).
      class(Evaluator), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: jac(:, :)
      self%n_gevals = self%n_gevals + 1
      call self%ls%jacobian(x, jac)
   end subroutine ev_jacobian

   recursive subroutine ev_constraints(self, x, h, g)
      !! Equality `h` and inequality `g` constraints. Problems that are not
      !! a `ConstrainedProblem` have none.
      class(Evaluator), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: h(:), g(:)
      if (.not. associated(self%cp)) return
      if (self%cp%n_eq > 0) call self%cp%eq(x, h)
      if (self%cp%n_ineq > 0) call self%cp%ineq(x, g)
   end subroutine ev_constraints

   recursive subroutine ev_constraint_jacobians(self, x, jh, jg)
      !! Jacobians of the equality (`jh`) and inequality (`jg`) constraints.
      class(Evaluator), intent(in out) :: self
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: jh(:, :), jg(:, :)
      if (.not. associated(self%cp)) return
      if (self%cp%n_eq > 0) call self%cp%eq_jac(x, jh)
      if (self%cp%n_ineq > 0) call self%cp%ineq_jac(x, jg)
   end subroutine ev_constraint_jacobians

   recursive logical function ev_report(self, iter, x, fx) result(stop)
      !! Forward the iteration to `Problem%monitor`. Returns `.true.` if the
      !! optimizer must stop.
      class(Evaluator), intent(in out) :: self
      integer, intent(in) :: iter
      real(pr), intent(in) :: x(:)
      real(pr), intent(in) :: fx
      if (self%use_monitor) then
         if (self%prob%monitor(iter, x, fx)) self%stop_requested = .true.
      end if
      stop = self%stop_requested
   end function ev_report

   logical function ev_exhausted(self)
      !! `.true.` once the evaluation budget is used up.
      class(Evaluator), intent(in) :: self
      ev_exhausted = self%n_fevals >= self%max_fevals
   end function ev_exhausted
end module ForTimize__evaluator
