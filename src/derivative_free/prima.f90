module ForTimize__derivative_free_prima
   !! Powell's derivative-free methods, from PRIMA.
   !!
   !! Wraps the modern Fortran reference implementation of Zaikun Zhang
   !! (https://github.com/libprima/prima, BSD-3).
   !!
   !! PRIMA's objective callbacks have no user argument, so the active
   !! problem is reached through a module-level context pointer that is saved
   !! and restored around every call: nested optimizations work, but these
   !! optimizers are not thread safe.
   !!
   !! References: M. J. D. Powell, The NEWUOA software for unconstrained
   !! optimization without derivatives (2006); The BOBYQA algorithm for bound
   !! constrained optimization without derivatives (2009); A direct search
   !! optimization method that models the objective and constraint functions
   !! by linear interpolation (COBYLA, 1994); UOBYQA: unconstrained
   !! optimization by quadratic approximation (2002).
   !! Z. Zhang, PRIMA: Reference Implementation for Powell's Methods with
   !! Modernization and Amelioration, http://www.libprima.net.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_INVALID_INPUT, &
      STATUS_SOLVER_FAILED
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use bobyqa_mod, only: prima_bobyqa => bobyqa
   use newuoa_mod, only: prima_newuoa => newuoa
   use uobyqa_mod, only: prima_uobyqa => uobyqa
   use cobyla_mod, only: prima_cobyla => cobyla
   implicit none
   private

   public :: PrimaOptimizer, BOBYQA, NEWUOA, UOBYQA, COBYLA

   type, abstract, extends(Optimizer) :: PrimaOptimizer
      !! Common settings of the PRIMA methods.
      !!
      !! They are trust-region methods on interpolation models: the trust
      !! region radius starts at `rhobeg` and the method stops when it reaches
      !! `xtol` (PRIMA `rhoend`), so `xtol` is roughly the accuracy of `x`.
      !! When `max_fevals` is not set, the budget is PRIMA's default of
      !! `500 * n` evaluations.
      real(pr) :: rhobeg = 0
         !! Initial trust region radius, about one tenth of the expected
         !! change of `x`. 0 uses PRIMA's default.
   contains
      procedure :: capabilities => unconstrained_capabilities
   end type PrimaOptimizer

   type, extends(PrimaOptimizer) :: BOBYQA
      !! Powell's BOBYQA: quadratic models, optional bounds. The usual choice
      !! for smooth problems without derivatives, with or without bounds.
   contains
      procedure :: solve => bobyqa_solve
      procedure :: capabilities => bobyqa_capabilities
      procedure :: name => bobyqa_name
   end type BOBYQA

   type, extends(PrimaOptimizer) :: NEWUOA
      !! Powell's NEWUOA: quadratic models, unconstrained.
   contains
      procedure :: solve => newuoa_solve
      procedure :: name => newuoa_name
   end type NEWUOA

   type, extends(PrimaOptimizer) :: UOBYQA
      !! Powell's UOBYQA: full quadratic models, unconstrained. Only for
      !! small problems (the work grows like n^4).
   contains
      procedure :: solve => uobyqa_solve
      procedure :: name => uobyqa_name
   end type UOBYQA

   type, extends(PrimaOptimizer) :: COBYLA
      !! Powell's COBYLA: linear models, bounds and nonlinear constraints
      !! (`ConstrainedProblem`). Equality constraints are passed as two
      !! inequalities. Robust but slower to converge than the quadratic
      !! methods.
      real(pr) :: ctol = 0
         !! Accepted constraint violation of the solution. 0 uses PRIMA's
         !! default (`sqrt(epsilon)`).
   contains
      procedure :: solve => cobyla_solve
      procedure :: capabilities => cobyla_capabilities
      procedure :: name => cobyla_name
   end type COBYLA

   type :: PrimaContext
      type(Evaluator) :: ev
      integer :: max_iter = 0
      integer :: n_iter = 0
      integer :: status = STATUS_CONVERGED !! Reason of a stop requested here
      integer :: n_eq = 0
      integer :: n_ineq = 0
   end type PrimaContext

   type(PrimaContext), pointer :: current => null()

contains

   ! ==========================================================================
   ! Names and capabilities
   ! --------------------------------------------------------------------------
   function bobyqa_name(self) result(name)
      class(BOBYQA), intent(in) :: self
      character(len=:), allocatable :: name
      name = "BOBYQA"
   end function bobyqa_name

   function newuoa_name(self) result(name)
      class(NEWUOA), intent(in) :: self
      character(len=:), allocatable :: name
      name = "NEWUOA"
   end function newuoa_name

   function uobyqa_name(self) result(name)
      class(UOBYQA), intent(in) :: self
      character(len=:), allocatable :: name
      name = "UOBYQA"
   end function uobyqa_name

   function cobyla_name(self) result(name)
      class(COBYLA), intent(in) :: self
      character(len=:), allocatable :: name
      name = "COBYLA"
   end function cobyla_name

   function bobyqa_capabilities(self) result(caps)
      class(BOBYQA), intent(in) :: self
      type(Capabilities) :: caps
      caps%bounds = .true.
   end function bobyqa_capabilities

   function unconstrained_capabilities(self) result(caps)
      class(PrimaOptimizer), intent(in) :: self
      type(Capabilities) :: caps
      caps = Capabilities()
   end function unconstrained_capabilities

   function cobyla_capabilities(self) result(caps)
      class(COBYLA), intent(in) :: self
      type(Capabilities) :: caps
      caps%bounds = .true.
      caps%constraints = .true.
   end function cobyla_capabilities

   ! ==========================================================================
   ! Solvers
   ! --------------------------------------------------------------------------
   recursive subroutine bobyqa_solve(self, ev, x, res)
      class(BOBYQA), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(PrimaContext), target :: ctx
      type(PrimaContext), pointer :: previous
      real(pr) :: f
      integer :: info

      call begin(self, ev, ctx, previous)
      if (ev%prob%has_bounds()) then
         if (self%rhobeg > 0) then
            call prima_bobyqa(calfun, x, f, xl=ev%prob%lb, xu=ev%prob%ub, &
               rhobeg=self%rhobeg, rhoend=rhoend(self), maxfun=maxfun(self, size(x)), &
               iprint=0, callback_fcn=callback, info=info)
         else
            call prima_bobyqa(calfun, x, f, xl=ev%prob%lb, xu=ev%prob%ub, &
               rhoend=rhoend(self), maxfun=maxfun(self, size(x)), &
               iprint=0, callback_fcn=callback, info=info)
         end if
      else
         if (self%rhobeg > 0) then
            call prima_bobyqa(calfun, x, f, rhobeg=self%rhobeg, &
               rhoend=rhoend(self), maxfun=maxfun(self, size(x)), &
               iprint=0, callback_fcn=callback, info=info)
         else
            call prima_bobyqa(calfun, x, f, rhoend=rhoend(self), &
               maxfun=maxfun(self, size(x)), iprint=0, callback_fcn=callback, info=info)
         end if
      end if
      call finish(ctx, previous, ev, f, info, res, "BOBYQA")
   end subroutine bobyqa_solve

   recursive subroutine newuoa_solve(self, ev, x, res)
      class(NEWUOA), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(PrimaContext), target :: ctx
      type(PrimaContext), pointer :: previous
      real(pr) :: f
      integer :: info

      call begin(self, ev, ctx, previous)
      if (self%rhobeg > 0) then
         call prima_newuoa(calfun, x, f, rhobeg=self%rhobeg, rhoend=rhoend(self), &
            maxfun=maxfun(self, size(x)), iprint=0, callback_fcn=callback, info=info)
      else
         call prima_newuoa(calfun, x, f, rhoend=rhoend(self), &
            maxfun=maxfun(self, size(x)), iprint=0, callback_fcn=callback, info=info)
      end if
      call finish(ctx, previous, ev, f, info, res, "NEWUOA")
   end subroutine newuoa_solve

   recursive subroutine uobyqa_solve(self, ev, x, res)
      class(UOBYQA), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(PrimaContext), target :: ctx
      type(PrimaContext), pointer :: previous
      real(pr) :: f
      integer :: info

      call begin(self, ev, ctx, previous)
      if (self%rhobeg > 0) then
         call prima_uobyqa(calfun, x, f, rhobeg=self%rhobeg, rhoend=rhoend(self), &
            maxfun=maxfun(self, size(x)), iprint=0, callback_fcn=callback, info=info)
      else
         call prima_uobyqa(calfun, x, f, rhoend=rhoend(self), &
            maxfun=maxfun(self, size(x)), iprint=0, callback_fcn=callback, info=info)
      end if
      call finish(ctx, previous, ev, f, info, res, "UOBYQA")
   end subroutine uobyqa_solve

   recursive subroutine cobyla_solve(self, ev, x, res)
      class(COBYLA), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(PrimaContext), target :: ctx
      type(PrimaContext), pointer :: previous
      real(pr) :: f, cstrv, ctol
      real(pr), allocatable :: lower(:), upper(:)
      integer :: info, m

      call begin(self, ev, ctx, previous)
      if (associated(ev%cp)) then
         ctx%n_eq = ev%cp%n_eq
         ctx%n_ineq = ev%cp%n_ineq
      end if
      m = ctx%n_ineq + 2 * ctx%n_eq

      if (ev%prob%has_bounds()) then
         lower = ev%prob%lb
         upper = ev%prob%ub
      else
         lower = spread(-huge(1._pr), 1, size(x))
         upper = spread(huge(1._pr), 1, size(x))
      end if
      ctol = self%ctol
      if (ctol <= 0) ctol = sqrt(epsilon(1._pr))

      if (self%rhobeg > 0) then
         call prima_cobyla(calcfc, m, x, f, cstrv, xl=lower, xu=upper, &
            rhobeg=self%rhobeg, rhoend=rhoend(self), ctol=ctol, &
            maxfun=maxfun(self, size(x)), iprint=0, callback_fcn=callback, info=info)
      else
         call prima_cobyla(calcfc, m, x, f, cstrv, xl=lower, xu=upper, &
            rhoend=rhoend(self), ctol=ctol, &
            maxfun=maxfun(self, size(x)), iprint=0, callback_fcn=callback, info=info)
      end if
      call finish(ctx, previous, ev, f, info, res, "COBYLA")
      if (res%status == STATUS_CONVERGED .and. cstrv > ctol) then
         res%status = STATUS_SOLVER_FAILED
         res%message = "COBYLA: no feasible point found"
      end if
   end subroutine cobyla_solve

   ! ==========================================================================
   ! Shared machinery
   ! --------------------------------------------------------------------------
   subroutine begin(self, ev, ctx, previous)
      class(PrimaOptimizer), intent(in) :: self
      type(Evaluator), intent(in) :: ev
      type(PrimaContext), target, intent(in out) :: ctx
      type(PrimaContext), pointer, intent(out) :: previous
      ctx%ev = ev
      ctx%max_iter = self%max_iter
      previous => current
      current => ctx
   end subroutine begin

   subroutine finish(ctx, previous, ev, f, info, res, name)
      type(PrimaContext), target, intent(in out) :: ctx
      type(PrimaContext), pointer, intent(in) :: previous
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in) :: f
      integer, intent(in) :: info
      type(OptimizeResult), intent(in out) :: res
      character(len=*), intent(in) :: name

      current => previous
      ev = ctx%ev
      res%f = f
      res%n_iter = ctx%n_iter

      select case (info)
       case (0, 1) ! SMALL_TR_RADIUS, FTARGET_ACHIEVED
         res%status = STATUS_CONVERGED
       case (3) ! MAXFUN_REACHED
         res%status = STATUS_MAX_FEVALS
       case (20) ! MAXTR_REACHED
         res%status = STATUS_MAX_ITER
       case (30) ! CALLBACK_TERMINATE
         res%status = ctx%status
       case (6, 100:) ! NO_SPACE_BETWEEN_BOUNDS, INVALID_INPUT, ...
         res%status = STATUS_INVALID_INPUT
         res%message = name // ": " // info_message(info)
       case default
         res%status = STATUS_SOLVER_FAILED
         res%message = name // ": " // info_message(info)
      end select
   end subroutine finish

   function info_message(info) result(msg)
      integer, intent(in) :: info
      character(len=:), allocatable :: msg
      select case (info)
       case (2)
         msg = "the trust-region subproblem failed"
       case (-1)
         msg = "NaN or Inf in x"
       case (-2)
         msg = "the objective or the constraints returned NaN or Inf"
       case (-3)
         msg = "NaN or Inf in the model"
       case (6)
         msg = "the bounds are too close to each other (ub - lb < 2 rhobeg)"
       case (7)
         msg = "rounding errors are becoming damaging"
       case (8)
         msg = "a linear constraint has a zero gradient"
       case (100)
         msg = "invalid input"
       case default
         msg = "failed"
      end select
   end function info_message

   real(pr) function rhoend(self)
      class(PrimaOptimizer), intent(in) :: self
      rhoend = self%xtol
      if (self%rhobeg > 0) rhoend = min(rhoend, self%rhobeg)
   end function rhoend

   integer function maxfun(self, n)
      !! Evaluation budget: `max_fevals` if set, else PRIMA's default.
      class(PrimaOptimizer), intent(in) :: self
      integer, intent(in) :: n
      integer, parameter :: maxfun_dim_dft = 500
      maxfun = self%max_fevals
      if (maxfun == huge(1)) maxfun = maxfun_dim_dft * n
   end function maxfun

   recursive subroutine calfun(x, f)
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: f
      f = current%ev%f(x)
   end subroutine calfun

   recursive subroutine calcfc(x, f, constr)
      !! Objective and constraints c(x) <= 0: [g; h; -h]
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: f
      real(pr), intent(out) :: constr(:)

      real(pr), allocatable :: h(:), g(:)
      type(PrimaContext), pointer :: ctx

      ctx => current
      allocate (h(ctx%n_eq), g(ctx%n_ineq))
      f = ctx%ev%f(x)
      call ctx%ev%constraints(x, h, g)
      constr(:ctx%n_ineq) = g
      constr(ctx%n_ineq + 1:ctx%n_ineq + ctx%n_eq) = h
      constr(ctx%n_ineq + ctx%n_eq + 1:) = -h
   end subroutine calcfc

   recursive subroutine callback(x, f, nf, tr, cstrv, nlconstr, terminate)
      !! Called by PRIMA after each trust-region iteration `tr`
      !! (and once with `tr = 0` before the first one).
      real(pr), intent(in) :: x(:)
      real(pr), intent(in) :: f
      integer, intent(in) :: nf
      integer, intent(in) :: tr
      real(pr), intent(in), optional :: cstrv
      real(pr), intent(in), optional :: nlconstr(:)
      logical, intent(out), optional :: terminate

      type(PrimaContext), pointer :: ctx
      logical :: stop

      ctx => current
      stop = .false.
      if (tr >= 1) then
         ctx%n_iter = tr
         if (ctx%ev%report(tr, x, f)) then
            ctx%status = STATUS_STOPPED_BY_USER
            stop = .true.
         else if (tr >= ctx%max_iter) then
            ctx%status = STATUS_MAX_ITER
            stop = .true.
         end if
      end if
      if (present(terminate)) terminate = stop
   end subroutine callback
end module ForTimize__derivative_free_prima
