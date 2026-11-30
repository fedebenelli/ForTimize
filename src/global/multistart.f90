module ForTimize__global_multistart
   !! Multistart: a local optimizer run from many starting points.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_FEVALS, &
      STATUS_STOPPED_BY_USER, STATUS_INVALID_INPUT, STATUS_NOT_RUN
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use ForTimize__minimize, only: default_optimizer
   use ForTimize__random, only: RandomStream
   use ForTimize__global_base, only: GlobalOptimizer, finite_bounds, &
      latin_hypercube
   implicit none
   private

   public :: MultiStart

   type, extends(GlobalOptimizer) :: MultiStart
      !! Runs `local` (by default the optimizer chosen by
      !! `default_optimizer`) from the initial `x` and from `n_starts - 1`
      !! points of a Latin hypercube sample of the bounds, and returns the
      !! best result. Runs that converged are preferred over runs that did
      !! not, so with a constrained local optimizer an infeasible point is
      !! not returned if a feasible one was found.
      !!
      !! It solves whatever its local optimizer solves (by default also
      !! nonlinear constraints), but it always needs finite bounds. One
      !! iteration is one local run; the problem's `monitor` is called after
      !! each run (not during them). `polish` is not used.
      integer :: n_starts = 20 !! Number of local runs
   contains
      procedure :: solve => ms_solve
      procedure :: capabilities => ms_capabilities
      procedure :: name => ms_name
   end type MultiStart

contains

   function ms_name(self) result(name)
      class(MultiStart), intent(in) :: self
      character(len=:), allocatable :: name
      name = "MultiStart"
      if (allocated(self%local)) name = name // "(" // self%local%name() // ")"
   end function ms_name

   function ms_capabilities(self) result(caps)
      class(MultiStart), intent(in) :: self
      type(Capabilities) :: caps
      if (allocated(self%local)) then
         caps = self%local%capabilities()
      else
         caps%constraints = .true.
      end if
      caps%bounds = .true.
      caps%requires_bounds = .true.
      caps%scalar_only = .false.
   end function ms_capabilities

   recursive subroutine ms_solve(self, ev, x, res)
      class(MultiStart), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(RandomStream) :: rng
      type(Capabilities) :: local_caps
      class(Optimizer), allocatable :: loc
      type(OptimizeResult) :: r
      real(pr), allocatable :: starts(:, :)
      real(pr) :: xbest(size(x)), xk(size(x)), fbest
      integer :: k, m, best_status
      logical :: best_ok

      if (.not. finite_bounds(ev, res)) return

      if (allocated(self%local)) then
         local_caps = self%local%capabilities()
         if (.not. local_caps%bounds) then
            res%status = STATUS_INVALID_INPUT
            res%message = "MultiStart: the local optimizer must support bounds"
            return
         end if
         allocate (loc, source=self%local)
      else
         call default_optimizer(ev%prob, size(x), loc)
      end if

      m = max(self%n_starts, 1)
      call rng%seed(self%seed)
      starts = latin_hypercube(rng, ev%prob%lb, ev%prob%ub, m)
      starts(:, 1) = x

      xbest = x
      fbest = huge(1._pr)
      best_ok = .false.
      best_status = STATUS_NOT_RUN
      res%status = STATUS_CONVERGED

      do k = 1, min(m, self%max_iter)
         if (ev%exhausted()) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if
         if (allocated(self%local)) then
            loc%max_fevals = min(self%local%max_fevals, ev%max_fevals - ev%n_fevals)
         else
            loc%max_fevals = ev%max_fevals - ev%n_fevals
         end if

         xk = starts(:, k)
         call loc%minimize(ev%prob, xk, r, monitor=.false.)
         ev%n_fevals = ev%n_fevals + r%n_fevals
         ev%n_gevals = ev%n_gevals + r%n_gevals
         res%n_iter = k

         if (r%status == STATUS_INVALID_INPUT) then
            res%status = STATUS_INVALID_INPUT
            res%message = "MultiStart: " // r%message
            return
         end if
         if (r%status /= STATUS_NOT_RUN) then
            if ((r%success .and. .not. best_ok) .or. &
               (r%success .eqv. best_ok) .and. r%f < fbest) then
               xbest = xk
               fbest = r%f
               best_ok = r%success
               best_status = r%status
            end if
         end if

         if (ev%report(k, xbest, fbest)) then
            res%status = STATUS_STOPPED_BY_USER
            exit
         end if
      end do

      ! Without any converged run, report why the best one stopped
      if (res%status == STATUS_CONVERGED .and. .not. best_ok) &
         res%status = best_status
      x = xbest
      res%f = fbest
   end subroutine ms_solve
end module ForTimize__global_multistart
