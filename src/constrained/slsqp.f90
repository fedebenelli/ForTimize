module ForTimize__constrained_slsqp
   !! SLSQP for problems with bounds and nonlinear constraints.
   !!
   !! Wraps the modern Fortran SLSQP of Jacob Williams
   !! (https://github.com/jacobwilliams/slsqp, BSD-3). The upstream solver
   !! type is extended to hold the evaluator, so no global state is used.
   !!
   !! Reference: D. Kraft, A software package for sequential quadratic
   !! programming, DFVLR-FB 88-28 (1988).
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_INVALID_INPUT, &
      STATUS_LINE_SEARCH_FAILED, STATUS_SOLVER_FAILED
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use slsqp_module, only: slsqp_solver
   implicit none
   private

   public :: SLSQP

   type, extends(Optimizer) :: SLSQP
      !! Sequential least squares quadratic programming. Solves problems
      !! with bounds, equality constraints \( h(x) = 0 \) and inequality
      !! constraints \( g(x) \le 0 \) (`ConstrainedProblem`), using
      !! gradients and constraint Jacobians (by finite differences unless the
      !! problem provides them).
      !!
      !! `ftol` is the required accuracy of the solution (SLSQP `acc`).
   contains
      procedure :: solve => slsqp_solve
      procedure :: capabilities => slsqp_capabilities
      procedure :: name => slsqp_name
   end type SLSQP

   type, extends(slsqp_solver) :: Bridge
      !! Upstream solver that knows the ForTimize problem.
      type(Evaluator) :: ev
      integer :: n_eq = 0
      integer :: n_ineq = 0
      integer :: status = -1 !! Status set from the callbacks (-1: none)
   end type Bridge

contains

   function slsqp_name(self) result(name)
      class(SLSQP), intent(in) :: self
      character(len=:), allocatable :: name
      name = "SLSQP"
   end function slsqp_name

   function slsqp_capabilities(self) result(caps)
      class(SLSQP), intent(in) :: self
      type(Capabilities) :: caps
      caps%uses_gradient = .true.
      caps%bounds = .true.
      caps%constraints = .true.
   end function slsqp_capabilities

   recursive subroutine slsqp_solve(self, ev, x, res)
      class(SLSQP), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(Bridge) :: solver
      real(pr), dimension(size(x)) :: lower, upper
      logical :: ok
      integer :: n, n_eq, n_ineq, istat, iterations
      character(len=:), allocatable :: msg

      n = size(x)
      iterations = 0
      lower = -huge(1._pr)
      upper = huge(1._pr)
      if (ev%prob%has_bounds()) then
         lower = ev%prob%lb
         upper = ev%prob%ub
      end if

      n_eq = 0
      n_ineq = 0
      if (associated(ev%cp)) then
         n_eq = ev%cp%n_eq
         n_ineq = ev%cp%n_ineq
      end if

      ! `initialize` resets the whole object, so set our components after it
      call solver%initialize(n, n_eq + n_ineq, n_eq, &
         self%max_iter, self%ftol, bridge_f, bridge_g, lower, upper, ok, &
         iprint=0, report=bridge_report)
      if (.not. ok) then
         res%status = STATUS_INVALID_INPUT
         res%message = "SLSQP: invalid settings"
         return
      end if
      solver%ev = ev
      solver%n_eq = n_eq
      solver%n_ineq = n_ineq

      call solver%optimize(x, istat, iterations, msg)
      ev = solver%ev

      select case (istat)
       case (0)
         res%status = STATUS_CONVERGED
       case (-2)
         res%status = solver%status
       case (9)
         res%status = STATUS_MAX_ITER
       case (8)
         res%status = STATUS_LINE_SEARCH_FAILED
         res%message = "SLSQP: " // msg
       case (:-3)
         res%status = STATUS_INVALID_INPUT
         res%message = "SLSQP: " // msg
       case default
         res%status = STATUS_SOLVER_FAILED
         res%message = "SLSQP: " // msg
      end select

      res%f = ev%f(x)
      res%n_iter = iterations
      call solver%destroy()
   end subroutine slsqp_solve

   recursive subroutine bridge_f(me, x, f, c)
      !! Objective and constraints, `c = [h, -g]` (SLSQP uses c >= 0).
      class(slsqp_solver), intent(inout) :: me
      real(pr), dimension(:), intent(in) :: x
      real(pr), intent(out) :: f
      real(pr), dimension(:), intent(out) :: c

      real(pr), allocatable :: h(:), g(:)

      select type (me)
       class is (Bridge)
         allocate (h(me%n_eq), g(me%n_ineq))
         if (me%ev%exhausted()) then
            me%status = STATUS_MAX_FEVALS
            call me%abort()
         end if
         f = me%ev%f(x)
         call me%ev%constraints(x, h, g)
         c(:me%n_eq) = h
         c(me%n_eq + 1:me%n_eq + me%n_ineq) = -g
      end select
   end subroutine bridge_f

   recursive subroutine bridge_g(me, x, g, a)
      !! Gradient of the objective and Jacobian of the constraints.
      class(slsqp_solver), intent(inout) :: me
      real(pr), dimension(:), intent(in) :: x
      real(pr), dimension(:), intent(out) :: g
      real(pr), dimension(:, :), intent(out) :: a

      real(pr), allocatable :: jh(:, :), jg(:, :)

      select type (me)
       class is (Bridge)
         allocate (jh(me%n_eq, size(x)), jg(me%n_ineq, size(x)))
         call me%ev%grad(x, g)
         call me%ev%constraint_jacobians(x, jh, jg)
         a(:me%n_eq, :) = jh
         a(me%n_eq + 1:me%n_eq + me%n_ineq, :) = -jg
      end select
   end subroutine bridge_g

   recursive subroutine bridge_report(me, iter, x, f, c)
      class(slsqp_solver), intent(inout) :: me
      integer, intent(in) :: iter
      real(pr), dimension(:), intent(in) :: x
      real(pr), intent(in) :: f
      real(pr), dimension(:), intent(in) :: c

      select type (me)
       class is (Bridge)
         if (iter < 1) return
         if (me%ev%report(iter, x, f)) then
            me%status = STATUS_STOPPED_BY_USER
            call me%abort()
         end if
      end select
   end subroutine bridge_report
end module ForTimize__constrained_slsqp
