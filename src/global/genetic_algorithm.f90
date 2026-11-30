module ForTimize__global_genetic_algorithm
   !! Genetic algorithm.
   !!
   !! Wraps PIKAIA, modern Fortran edition by J. Williams
   !! (https://github.com/jacobwilliams/pikaia, BSD-3-Clause).
   !!
   !! Reference: P. Charbonneau and B. Knapp, A user's guide to PIKAIA 1.0,
   !! NCAR Technical Note 418+IA (1995).
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_INVALID_INPUT
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__global_base, only: GlobalOptimizer, finite_bounds, polish_point
   use pikaia_module, only: pikaia_class
   implicit none
   private

   public :: GeneticAlgorithm

   type, extends(GlobalOptimizer) :: GeneticAlgorithm
      !! PIKAIA genetic algorithm: decimal encoding, one- and two-point
      !! crossover, adaptive mutation, full generational replacement with
      !! elitism. A tenth of the initial population is set to the initial
      !! `x`.
      !!
      !! One iteration is one generation. Converges when the best value
      !! changed by at most `tol` during `window` generations. The encoding
      !! resolves `digits` significant digits of `x` within the bounds, so
      !! `polish` is recommended.
      integer :: population = 100 !! Individuals per generation
      integer :: digits = 6 !! Significant digits of the encoding
      real(pr) :: crossover = 0.85_pr !! Crossover probability
      real(pr) :: tol = 1e-4_pr !! Absolute tolerance on the best value
      integer :: window = 20 !! Generations within `tol` to converge
   contains
      procedure :: solve => ga_solve
      procedure :: name => ga_name
   end type GeneticAlgorithm

   type, extends(pikaia_class) :: Bridge
      !! PIKAIA solver holding the evaluator
      type(Evaluator) :: ev
      real(pr), allocatable :: xbest(:)
      real(pr) :: fbest = huge(1._pr)
      integer :: generations = 0
      integer :: status = STATUS_MAX_ITER
      logical :: stopped = .false.
   end type Bridge

   logical :: running = .false.
      !! Set while a run is active: PIKAIA is not reentrant, so a nested
      !! run of the same optimizer is refused (not thread safe)

contains

   function ga_name(self) result(name)
      class(GeneticAlgorithm), intent(in) :: self
      character(len=:), allocatable :: name
      name = "GeneticAlgorithm"
   end function ga_name

   recursive subroutine ga_solve(self, ev, x, res)
      class(GeneticAlgorithm), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(Bridge) :: solver
      real(pr) :: fitness
      integer :: n, istat

      if (.not. finite_bounds(ev, res)) return
      if (running) then
         res%status = STATUS_INVALID_INPUT
         res%message = "GeneticAlgorithm: cannot run inside an objective that is " // &
            "itself being minimized by GeneticAlgorithm"
         return
      end if
      n = size(x)

      ! `init` resets the whole object, so the bridge is set up after it
      call solver%init(n, ev%prob%lb, ev%prob%ub, bridge_f, istat, &
         iter_f=bridge_report, np=max(2 * (self%population / 2), 2), &
         ngen=max(self%max_iter, 1), nd=self%digits, pcross=self%crossover, &
         ivrb=0, convergence_tol=self%tol, &
         convergence_window=self%window, &
         iseed=modulo(self%seed, huge(1) - 1) + 1)
      if (istat /= 0) then
         res%status = STATUS_INVALID_INPUT
         res%message = "GeneticAlgorithm: invalid settings"
         return
      end if
      solver%ev = ev
      solver%xbest = x

      running = .true.
      call solver%solve(x, fitness, istat)
      running = .false.
      ev = solver%ev

      x = solver%xbest
      res%n_iter = solver%generations
      if (solver%stopped) then
         res%status = solver%status
      else if (solver%generations < self%max_iter) then
         res%status = STATUS_CONVERGED
      else
         res%status = STATUS_MAX_ITER
      end if

      res%f = solver%fbest
      if (self%polish .and. res%status /= STATUS_STOPPED_BY_USER) &
         call polish_point(self, ev, x, res%f)
      if (ev%stop_requested) res%status = STATUS_STOPPED_BY_USER
   end subroutine ga_solve

   subroutine bridge_f(me, x, f)
      !! PIKAIA maximizes the fitness, so it is minus the objective. After a
      !! stop the objective is no longer evaluated (PIKAIA itself cannot be
      !! interrupted, it only finishes its remaining generations).
      class(pikaia_class), intent(in out) :: me
      real(pr), intent(in) :: x(:)
      real(pr), intent(out) :: f
      real(pr) :: fx
      f = -huge(1._pr)
      select type (me)
       class is (Bridge)
         if (me%stopped) return
         if (me%ev%exhausted()) then
            me%stopped = .true.
            me%status = STATUS_MAX_FEVALS
            return
         end if
         fx = me%ev%f(x)
         if (fx < me%fbest) then
            me%fbest = fx
            me%xbest = x
         end if
         f = -fx
      end select
   end subroutine bridge_f

   subroutine bridge_report(me, iter, x, f)
      class(pikaia_class), intent(in out) :: me
      integer, intent(in) :: iter
      real(pr), intent(in) :: x(:)
      real(pr), intent(in) :: f
      select type (me)
       class is (Bridge)
         if (me%stopped) return
         me%generations = iter
         if (me%ev%report(iter, me%xbest, me%fbest)) then
            me%stopped = .true.
            me%status = STATUS_STOPPED_BY_USER
         end if
      end select
   end subroutine bridge_report
end module ForTimize__global_genetic_algorithm
