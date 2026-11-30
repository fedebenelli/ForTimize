module ForTimize__global_differential_evolution
   !! Differential evolution.
   !!
   !! Reference: R. Storn and K. Price, Differential evolution - a simple and
   !! efficient heuristic for global optimization over continuous spaces,
   !! Journal of Global Optimization 11 (1997) 341-359.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_INVALID_INPUT
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__random, only: RandomStream
   use ForTimize__global_base, only: GlobalOptimizer, finite_bounds, &
      latin_hypercube, polish_point
   implicit none
   private

   public :: DifferentialEvolution

   type, extends(GlobalOptimizer) :: DifferentialEvolution
      !! Differential evolution with binomial crossover. The population is
      !! initialized by Latin hypercube sampling and includes the initial
      !! `x`. Each trial vector replaces its parent as soon as it is not
      !! worse.
      !!
      !! One iteration is one generation. Converges when the standard
      !! deviation of the population values is at most
      !! `ftol + tol * |mean|`.
      integer :: population = 0
         !! Population size; 0 means `max(15 n, 10)`
      character(len=20) :: strategy = "best1bin"
         !! Mutation strategy: `"best1bin"` (\( v = x_{best} + F (x_{r1} - x_{r2}) \)),
         !! `"rand1bin"` (\( v = x_{r3} + F (x_{r1} - x_{r2}) \)) or
         !! `"currenttobest1bin"` (\( v = x_i + F (x_{best} - x_i) + F (x_{r1} - x_{r2}) \))
      real(pr) :: mutation = 0.5_pr
         !! Lower end of the differential weight \(F\)
      real(pr) :: mutation_max = 1._pr
         !! Upper end of \(F\). \(F\) is drawn in `[mutation, mutation_max]`
         !! at each generation (dithering); set both equal for a fixed \(F\).
      real(pr) :: crossover = 0.7_pr !! Crossover probability
      real(pr) :: tol = 0.01_pr !! Relative tolerance on the population spread
   contains
      procedure :: solve => de_solve
      procedure :: name => de_name
   end type DifferentialEvolution

contains

   function de_name(self) result(name)
      class(DifferentialEvolution), intent(in) :: self
      character(len=:), allocatable :: name
      name = "DifferentialEvolution"
   end function de_name

   recursive subroutine de_solve(self, ev, x, res)
      class(DifferentialEvolution), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(RandomStream) :: rng
      real(pr), allocatable :: pop(:, :), fpop(:), lb(:), ub(:)
      real(pr) :: trial(size(x)), mutant(size(x)), fbest, ft, F
      integer :: n, np, i, j, jrand, ibest, gen, r(3), strategy

      if (.not. finite_bounds(ev, res)) return
      select case (trim(self%strategy))
       case ("best1bin")
         strategy = 1
       case ("rand1bin")
         strategy = 2
       case ("currenttobest1bin")
         strategy = 3
       case default
         res%status = STATUS_INVALID_INPUT
         res%message = "DifferentialEvolution: unknown strategy '" // &
            trim(self%strategy) // "'"
         return
      end select

      n = size(x)
      lb = ev%prob%lb
      ub = ev%prob%ub
      np = self%population
      if (np <= 0) np = max(15 * n, 10)
      np = max(np, 5)

      call rng%seed(self%seed)
      allocate (fpop(np))
      pop = latin_hypercube(rng, lb, ub, np)
      pop(:, 1) = x

      res%status = STATUS_MAX_ITER
      ibest = 1
      fpop = huge(1._pr)
      do i = 1, np
         if (ev%exhausted()) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if
         fpop(i) = ev%f(pop(:, i))
         if (fpop(i) < fpop(ibest)) ibest = i
      end do
      fbest = fpop(ibest)

      gen = 0
      if (res%status /= STATUS_MAX_FEVALS) then
         generations: do gen = 1, self%max_iter
            F = self%mutation + rng%uniform() * (self%mutation_max - self%mutation)
            do i = 1, np
               if (ev%exhausted()) then
                  res%status = STATUS_MAX_FEVALS
                  exit generations
               end if
               call pick_distinct(rng, np, i, r)
               select case (strategy)
                case (1)
                  mutant = pop(:, ibest) + F * (pop(:, r(1)) - pop(:, r(2)))
                case (2)
                  mutant = pop(:, r(3)) + F * (pop(:, r(1)) - pop(:, r(2)))
                case (3)
                  mutant = pop(:, i) + F * (pop(:, ibest) - pop(:, i)) &
                     + F * (pop(:, r(1)) - pop(:, r(2)))
               end select

               jrand = rng%integer(1, n)
               do j = 1, n
                  if (j == jrand .or. rng%uniform() < self%crossover) then
                     trial(j) = mutant(j)
                  else
                     trial(j) = pop(j, i)
                  end if
                  ! A component outside the box is redrawn inside it
                  if (trial(j) < lb(j) .or. trial(j) > ub(j)) &
                     trial(j) = lb(j) + rng%uniform() * (ub(j) - lb(j))
               end do

               ft = ev%f(trial)
               if (ft <= fpop(i)) then
                  pop(:, i) = trial
                  fpop(i) = ft
                  if (ft < fbest) then
                     ibest = i
                     fbest = ft
                  end if
               end if
            end do

            if (ev%report(gen, pop(:, ibest), fbest)) then
               res%status = STATUS_STOPPED_BY_USER
               exit generations
            end if
            if (std_dev(fpop) <= self%ftol + self%tol * abs(sum(fpop) / np)) then
               res%status = STATUS_CONVERGED
               exit generations
            end if
         end do generations
      end if

      x = pop(:, ibest)
      res%n_iter = min(gen, self%max_iter)
      if (self%polish .and. res%status /= STATUS_STOPPED_BY_USER) &
         call polish_point(self, ev, x, fbest)
      if (ev%stop_requested) res%status = STATUS_STOPPED_BY_USER
      res%f = fbest
   end subroutine de_solve

   subroutine pick_distinct(rng, np, i, r)
      !! Three distinct indices in `1:np`, all different from `i`.
      type(RandomStream), intent(in out) :: rng
      integer, intent(in) :: np, i
      integer, intent(out) :: r(3)
      integer :: k
      do k = 1, 3
         do
            r(k) = rng%integer(1, np)
            if (r(k) /= i .and. all(r(:k - 1) /= r(k))) exit
         end do
      end do
   end subroutine pick_distinct

   pure real(pr) function std_dev(v)
      !! Standard deviation of `v`.
      real(pr), intent(in) :: v(:)
      real(pr) :: mean
      mean = sum(v) / size(v)
      std_dev = sqrt(sum((v - mean)**2) / size(v))
   end function std_dev
end module ForTimize__global_differential_evolution
