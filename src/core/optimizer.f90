module ForTimize__optimizer
   !! Abstract optimizer.
   !!
   !! Every algorithm extends `Optimizer` and implements
   !!
   !! - `solve(self, ev, x, res)`: the algorithm itself. It evaluates the
   !!   problem only through the `Evaluator` `ev`, updates `x` to the best
   !!   point found and sets `res%f`, `res%n_iter` and `res%status`.
   !! - `capabilities(self)`: what kind of problems the algorithm can solve.
   !! - `name(self)` (optional): name reported in `OptimizeResult%solver`.
   !!
   !! Users call `optimizer%minimize(problem, x, result)` (or the free
   !! `minimize` procedure). It validates the problem against the
   !! capabilities, prepares the evaluator, calls `solve`, and fills in the
   !! remaining fields of the result.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_INVALID_INPUT, &
      STATUS_NOT_RUN, status_message
   use ForTimize__problem, only: Problem, ConstrainedProblem, LeastSquaresProblem
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   implicit none
   private

   public :: Optimizer, Capabilities, check_compatibility

   type :: Capabilities
      !! Kinds of problems an optimizer supports.
      logical :: uses_gradient = .false.
         !! Uses the gradient (finite differences are used when the problem
         !! does not provide an analytic one)
      logical :: bounds = .false. !! Supports bounds `lb <= x <= ub`
      logical :: requires_bounds = .false.
         !! Needs bounds (e.g. global and 1-D methods)
      logical :: constraints = .false. !! Supports `ConstrainedProblem`
      logical :: least_squares_only = .false.
         !! Only solves `LeastSquaresProblem`
      logical :: scalar_only = .false. !! Only solves 1-D problems
   end type Capabilities

   type, abstract :: Optimizer
      integer :: max_iter = 10000 !! Maximum number of iterations
      integer :: max_fevals = huge(1) !! Maximum number of objective evaluations
      real(pr) :: ftol = 1e-8_pr !! Tolerance on the objective function
      real(pr) :: xtol = 1e-8_pr !! Tolerance on the variables
      real(pr) :: gtol = 1e-6_pr !! Tolerance on the gradient norm
   contains
      procedure(solve_interface), deferred :: solve
      procedure(capabilities_interface), deferred :: capabilities
      procedure :: name => optimizer_name
      procedure :: minimize => optimizer_minimize
   end type Optimizer

   abstract interface
      recursive subroutine solve_interface(self, ev, x, res)
         import Optimizer, Evaluator, OptimizeResult, pr
         class(Optimizer), intent(in out) :: self
         type(Evaluator), intent(in out) :: ev
         real(pr), intent(in out) :: x(:)
         type(OptimizeResult), intent(in out) :: res
      end subroutine solve_interface

      function capabilities_interface(self) result(caps)
         import Optimizer, Capabilities
         class(Optimizer), intent(in) :: self
         type(Capabilities) :: caps
      end function capabilities_interface
   end interface

contains

   function optimizer_name(self) result(name)
      class(Optimizer), intent(in) :: self
      character(len=:), allocatable :: name
      name = "unnamed optimizer"
   end function optimizer_name

   recursive subroutine optimizer_minimize(self, prob, x, res, monitor)
      !! Minimize `prob` starting from `x`. On exit `x` is the best point.
      class(Optimizer), intent(in out) :: self
      class(Problem), target, intent(in out) :: prob
      real(pr), intent(in out) :: x(:) !! Initial guess and final point
      type(OptimizeResult), intent(out) :: res
      logical, optional, intent(in) :: monitor
         !! Call `prob%monitor` at each iteration (default `.true.`)

      type(Evaluator) :: ev
      character(len=:), allocatable :: err

      res%solver = self%name()

      call check_compatibility(self%capabilities(), prob, x, err)
      if (allocated(err)) then
         res%status = STATUS_INVALID_INPUT
         res%message = err
         res%x = x
         return
      end if

      if (prob%has_bounds()) x = min(max(x, prob%lb), prob%ub)

      call ev%init(prob, self%max_fevals, monitor)
      res%status = STATUS_NOT_RUN
      call self%solve(ev, x, res)

      res%x = x
      res%n_fevals = ev%n_fevals
      res%n_gevals = ev%n_gevals
      res%success = res%status == STATUS_CONVERGED
      if (.not. allocated(res%message)) res%message = status_message(res%status)
   end subroutine optimizer_minimize

   subroutine check_compatibility(caps, prob, x, err)
      !! Check that `prob` is well defined and that an optimizer with
      !! capabilities `caps` can solve it. `err` is allocated with the
      !! reason when it cannot.
      type(Capabilities), intent(in) :: caps
      class(Problem), intent(in) :: prob
      real(pr), intent(in) :: x(:)
      character(len=:), allocatable, intent(out) :: err

      integer :: n

      n = size(x)

      if (n < 1) then
         err = "The problem has no variables"
         return
      end if

      if (allocated(prob%lb) .neqv. allocated(prob%ub)) then
         err = "Only one of `lb` and `ub` is set; set both or none"
         return
      end if

      if (prob%has_bounds()) then
         if (size(prob%lb) /= n .or. size(prob%ub) /= n) then
            err = "The size of `lb`/`ub` differs from the size of `x`"
            return
         end if
         if (any(prob%lb > prob%ub)) then
            err = "Some lower bound is larger than its upper bound"
            return
         end if
         if (.not. caps%bounds) then
            err = "The optimizer does not support bounds"
            return
         end if
      else if (caps%requires_bounds) then
         err = "The optimizer requires bounds (`lb` and `ub`)"
         return
      end if

      if (caps%scalar_only .and. n /= 1) then
         err = "The optimizer only solves one-dimensional problems"
         return
      end if

      select type (prob)
       class is (ConstrainedProblem)
         if (prob%n_eq < 0 .or. prob%n_ineq < 0) then
            err = "`n_eq` and `n_ineq` must be non negative"
            return
         end if
         if (prob%n_constraints() > 0 .and. .not. caps%constraints) then
            err = "The optimizer does not support nonlinear constraints"
            return
         end if
       class is (LeastSquaresProblem)
         if (prob%m < 1) then
            err = "Set the number of residuals `m` of the LeastSquaresProblem"
            return
         end if
      end select

      if (caps%least_squares_only) then
         select type (prob)
          class is (LeastSquaresProblem)
          class default
            err = "The optimizer only solves LeastSquaresProblem"
            return
         end select
      end if
   end subroutine check_compatibility
end module ForTimize__optimizer
