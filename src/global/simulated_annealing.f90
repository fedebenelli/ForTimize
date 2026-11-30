module ForTimize__global_simulated_annealing
   !! Simulated annealing.
   !!
   !! Wraps the modern Fortran simulated annealing of J. Williams
   !! (https://github.com/jacobwilliams/simulated-annealing, BSD-3-Clause).
   !!
   !! References:
   !!
   !! - A. Corana, M. Marchesi, C. Martini and S. Ridella, Minimizing
   !!   multimodal functions of continuous variables with the "simulated
   !!   annealing" algorithm, ACM Transactions on Mathematical Software 13
   !!   (1987) 262-280.
   !! - W. L. Goffe, G. D. Ferrier and J. Rogers, Global optimization of
   !!   statistical functions with simulated annealing, Journal of
   !!   Econometrics 60 (1994) 65-99.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_INVALID_INPUT, &
      STATUS_SOLVER_FAILED
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__global_base, only: GlobalOptimizer, finite_bounds, polish_point
   use simulated_annealing_module, only: simulated_annealing_type
   implicit none
   private

   public :: SimulatedAnnealing

   type, extends(GlobalOptimizer) :: SimulatedAnnealing
      !! Corana's simulated annealing with adaptive step lengths and
      !! geometric cooling, starting from the initial `x`.
      !!
      !! One iteration is one temperature level, `n * steps * cycles`
      !! evaluations. Converges when the best value of the last `neps`
      !! temperature levels changed by at most `ftol`.
      !!
      !! The upstream code draws its random numbers with the intrinsic
      !! `random_number`; the wrapper restores the caller's random state
      !! afterwards.
      real(pr) :: temperature = 5 !! Initial temperature
      real(pr) :: cooling = 0.85_pr !! Temperature reduction factor
      integer :: steps = 20
         !! Evaluations per variable between step length adjustments
      integer :: cycles = 5
         !! Step adjustments per temperature level (Goffe et al.); 0 means
         !! Corana's `max(100, 5 n)`, slower but more thorough
      integer :: neps = 4
         !! Number of temperature levels compared for convergence
   contains
      procedure :: solve => sa_solve
      procedure :: name => sa_name
   end type SimulatedAnnealing

   type, extends(simulated_annealing_type) :: Bridge
      !! Annealing solver holding the evaluator
      type(Evaluator) :: ev
      real(pr), allocatable :: xbest(:)
      real(pr) :: fbest = huge(1._pr)
      integer :: per_level = 1 !! Evaluations per temperature level
      integer :: level = 0
      integer :: max_iter = huge(1)
      integer :: status = STATUS_CONVERGED
   end type Bridge

   logical :: running = .false.
      !! Set while a run is active: the upstream annealing code is not reentrant, so a nested
      !! run of the same optimizer is refused (not thread safe)

contains

   function sa_name(self) result(name)
      class(SimulatedAnnealing), intent(in) :: self
      character(len=:), allocatable :: name
      name = "SimulatedAnnealing"
   end function sa_name

   recursive subroutine sa_solve(self, ev, x, res)
      class(SimulatedAnnealing), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(Bridge) :: solver
      real(pr) :: t, fopt, vm(size(x)), xopt(size(x))
      integer :: n, nt, nacc, nfcnev, ier, unit, k
      integer, allocatable :: saved_seed(:)

      if (.not. finite_bounds(ev, res)) return
      if (running) then
         res%status = STATUS_INVALID_INPUT
         res%message = "SimulatedAnnealing: cannot run inside an objective that is " // &
            "itself being minimized by SimulatedAnnealing"
         return
      end if
      if (self%temperature < 0 .or. self%cooling <= 0 .or. self%cooling >= 1) then
         res%status = STATUS_INVALID_INPUT
         res%message = "SimulatedAnnealing: needs temperature >= 0 and 0 < cooling < 1"
         return
      end if

      n = size(x)
      nt = self%cycles
      if (nt <= 0) nt = max(100, 5 * n)

      ! The upstream messages go to a scratch file
      open (newunit=unit, status="scratch", action="write")
      call random_seed(size=k)
      allocate (saved_seed(k))
      call random_seed(get=saved_seed)

      call solver%initialize(n, ev%prob%lb, ev%prob%ub, eps=self%ftol, &
         ns=max(self%steps, 1), nt=nt, neps=max(self%neps, 1), &
         maxevl=huge(1) - 1, iprint=0, iunit=unit, &
         iseed1=self%seed, iseed2=self%seed + 1, fcn=bridge_f)
      solver%ev = ev
      solver%xbest = x
      solver%per_level = n * max(self%steps, 1) * nt
      solver%max_iter = self%max_iter

      t = self%temperature
      vm = ev%prob%ub - ev%prob%lb
      running = .true.
      call solver%optimize(x, self%cooling, t, vm, xopt, fopt, nacc, nfcnev, ier)
      running = .false.
      ev = solver%ev

      call random_seed(put=saved_seed)
      close (unit)

      x = solver%xbest
      res%f = solver%fbest
      res%n_iter = solver%level
      select case (ier)
       case (0, 5)
         ! 5: every step length collapsed below the threshold
         res%status = STATUS_CONVERGED
       case (1)
         res%status = STATUS_MAX_FEVALS
       case (4)
         res%status = solver%status
       case (3)
         res%status = STATUS_INVALID_INPUT
       case default
         res%status = STATUS_SOLVER_FAILED
      end select

      if (self%polish .and. res%status /= STATUS_STOPPED_BY_USER) &
         call polish_point(self, ev, x, res%f)
      if (ev%stop_requested) res%status = STATUS_STOPPED_BY_USER
   end subroutine sa_solve

   subroutine bridge_f(me, x, f, istat)
      class(simulated_annealing_type), intent(in out) :: me
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: f
      integer, intent(out) :: istat
      f = huge(1._pr)
      istat = 0
      select type (me)
       class is (Bridge)
         if (me%status /= STATUS_CONVERGED) then
            istat = -2
            return
         end if
         if (me%ev%exhausted()) then
            me%status = STATUS_MAX_FEVALS
            istat = -2
            return
         end if
         f = me%ev%f(x)
         if (f < me%fbest) then
            me%fbest = f
            me%xbest = x
         end if
         if (mod(me%ev%n_fevals, me%per_level) == 0) then
            me%level = me%level + 1
            if (me%ev%report(me%level, me%xbest, me%fbest)) then
               me%status = STATUS_STOPPED_BY_USER
            else if (me%level >= me%max_iter) then
               me%status = STATUS_MAX_ITER
            end if
         end if
      end select
   end subroutine bridge_f
end module ForTimize__global_simulated_annealing
