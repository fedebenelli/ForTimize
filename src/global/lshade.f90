module ForTimize__global_lshade
   !! The L-SHADE algorithm, success-history adaptive differential evolution with linear
   !! population size reduction.
   !!
   !! References:
   !!
   !! - R. Tanabe and A. Fukunaga, Success-history based parameter adaptation
   !!   for differential evolution, IEEE Congress on Evolutionary
   !!   Computation (2013) 71-78.
   !! - R. Tanabe and A. S. Fukunaga, Improving the search performance of
   !!   SHADE using linear population size reduction, IEEE Congress on
   !!   Evolutionary Computation (2014) 1658-1665.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__random, only: RandomStream
   use ForTimize__global_base, only: GlobalOptimizer, finite_bounds, &
      latin_hypercube, polish_point, sort_index
   implicit none
   private

   public :: LSHADE

   type, extends(GlobalOptimizer) :: LSHADE
      !! Differential evolution with current-to-pbest/1 mutation, an
      !! archive of replaced parents, and \(F\) and \(CR\) adapted from a
      !! memory of the values that produced improvements. The population
      !! shrinks linearly from `population` to 4 over `budget` evaluations.
      !!
      !! One iteration is one generation. Converges when the standard
      !! deviation of the population values is at most
      !! `ftol + tol * |mean|`; otherwise it runs until `budget` is used
      !! (`STATUS_MAX_FEVALS`).
      integer :: population = 0
         !! Initial population size; 0 means `18 n` (at least 10)
      integer :: budget = 0
         !! Planned number of evaluations, used for the population reduction;
         !! 0 means `min(max_fevals, 10000 n)`
      integer :: memory = 6 !! Size of the success-history memory
      real(pr) :: pbest = 0.11_pr
         !! Fraction of the best individuals used in the mutation
      real(pr) :: archive_rate = 2.6_pr
         !! Archive size relative to the population
      real(pr) :: tol = 1e-8_pr
         !! Relative tolerance on the population spread
   contains
      procedure :: solve => lshade_solve
      procedure :: name => lshade_name
   end type LSHADE

   real(pr), parameter :: terminal = -1 !! Marks a memory slot with CR = 0

contains

   function lshade_name(self) result(name)
      class(LSHADE), intent(in) :: self
      character(len=:), allocatable :: name
      name = "LSHADE"
   end function lshade_name

   recursive subroutine lshade_solve(self, ev, x, res)
      class(LSHADE), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      real(pr), parameter :: pi = acos(-1._pr)
      type(RandomStream) :: rng
      real(pr), allocatable :: pop(:, :), fpop(:), arch(:, :), lb(:), ub(:)
      real(pr), allocatable :: mcr(:), mf(:), scr(:), sf(:), sdf(:), cr(:), f(:)
      real(pr), allocatable :: trials(:, :), ftrial(:), newpop(:, :), newf(:)
      integer, allocatable :: order(:)
      real(pr) :: fbest, xbest(size(x)), mean
      integer :: n, np, np_init, np_min, budget, na, na_max, h, k, i, j, gen
      integer :: ns, r, ip, r1, r2, jrand, npbest, nfe0

      if (.not. finite_bounds(ev, res)) return

      n = size(x)
      lb = ev%prob%lb
      ub = ev%prob%ub
      np_init = self%population
      if (np_init <= 0) np_init = max(18 * n, 10)
      np_init = max(np_init, 5)
      np_min = 4
      budget = self%budget
      if (budget <= 0) budget = min(ev%max_fevals, 10000 * n)
      h = max(self%memory, 1)

      call rng%seed(self%seed)
      np = np_init
      pop = latin_hypercube(rng, lb, ub, np)
      pop(:, 1) = x
      allocate (fpop(np))
      na_max = max(int(self%archive_rate * np), 0)
      allocate (arch(n, max(na_max, 1)))
      na = 0
      allocate (mcr(h), mf(h))
      mcr = 0.5_pr
      mf = 0.5_pr
      k = 1

      nfe0 = ev%n_fevals
      fbest = huge(1._pr)
      xbest = x
      res%status = STATUS_MAX_ITER
      gen = 0
      do i = 1, np
         if (ev%exhausted()) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if
         fpop(i) = ev%f(pop(:, i))
         if (fpop(i) < fbest) then
            fbest = fpop(i)
            xbest = pop(:, i)
         end if
      end do

      if (res%status /= STATUS_MAX_FEVALS) then
         generations: do gen = 1, self%max_iter
            allocate (cr(np), f(np), trials(n, np), ftrial(np))
            allocate (scr(np), sf(np), sdf(np))
            ns = 0
            order = sort_index(fpop(:np))
            npbest = max(2, nint(self%pbest * np))

            do i = 1, np
               ! Parameters from a random memory slot
               r = rng%integer(1, h)
               if (mcr(r) == terminal) then
                  cr(i) = 0
               else
                  cr(i) = min(1._pr, max(0._pr, mcr(r) + 0.1_pr * rng%normal()))
               end if
               do
                  f(i) = mf(r) + 0.1_pr * tan(pi * (rng%uniform() - 0.5_pr))
                  if (f(i) > 0) exit
               end do
               f(i) = min(f(i), 1._pr)

               ! current-to-pbest/1 with archive
               ip = order(rng%integer(1, npbest))
               do
                  r1 = rng%integer(1, np)
                  if (r1 /= i) exit
               end do
               do
                  r2 = rng%integer(1, np + na)
                  if (r2 /= i .and. r2 /= r1) exit
               end do
               jrand = rng%integer(1, n)
               do j = 1, n
                  if (j == jrand .or. rng%uniform() < cr(i)) then
                     trials(j, i) = pop(j, i) + f(i) * (pop(j, ip) - pop(j, i)) &
                        + f(i) * (pop(j, r1) - member(j, r2))
                     ! Halfway between the parent and the violated bound
                     if (trials(j, i) < lb(j)) trials(j, i) = 0.5_pr * (lb(j) + pop(j, i))
                     if (trials(j, i) > ub(j)) trials(j, i) = 0.5_pr * (ub(j) + pop(j, i))
                  else
                     trials(j, i) = pop(j, i)
                  end if
               end do
            end do

            ! Evaluate the trial vectors, then select (generational update)
            do i = 1, np
               if (ev%exhausted()) then
                  res%status = STATUS_MAX_FEVALS
                  exit generations
               end if
               ftrial(i) = ev%f(trials(:, i))
               if (ftrial(i) < fbest) then
                  fbest = ftrial(i)
                  xbest = trials(:, i)
               end if
            end do
            do i = 1, np
               if (ftrial(i) <= fpop(i)) then
                  if (ftrial(i) < fpop(i)) then
                     ns = ns + 1
                     scr(ns) = cr(i)
                     sf(ns) = f(i)
                     sdf(ns) = fpop(i) - ftrial(i)
                     call add_to_archive(pop(:, i))
                  end if
                  pop(:, i) = trials(:, i)
                  fpop(i) = ftrial(i)
               end if
            end do

            ! Update the memory with weighted Lehmer means
            if (ns > 0) then
               sdf(:ns) = sdf(:ns) / sum(sdf(:ns))
               if (mcr(k) == terminal .or. maxval(scr(:ns)) == 0) then
                  mcr(k) = terminal
               else
                  mcr(k) = sum(sdf(:ns) * scr(:ns)**2) / sum(sdf(:ns) * scr(:ns))
               end if
               mf(k) = sum(sdf(:ns) * sf(:ns)**2) / sum(sdf(:ns) * sf(:ns))
               k = modulo(k, h) + 1
            end if
            deallocate (cr, f, trials, ftrial, scr, sf, sdf)

            ! Linear population size reduction: drop the worst
            i = nint(np_init + (np_min - np_init) * &
               real(ev%n_fevals - nfe0, pr) / budget)
            i = max(np_min, min(np, i))
            if (i < np) then
               order = sort_index(fpop(:np))
               newpop = pop(:, order(:i))
               newf = fpop(order(:i))
               np = i
               pop = newpop
               fpop = newf
               na_max = max(int(self%archive_rate * np), 0)
               na = min(na, na_max)
            end if

            if (ev%report(gen, xbest, fbest)) then
               res%status = STATUS_STOPPED_BY_USER
               exit generations
            end if
            mean = sum(fpop(:np)) / np
            if (sqrt(sum((fpop(:np) - mean)**2) / np) <= self%ftol + self%tol * abs(mean)) then
               res%status = STATUS_CONVERGED
               exit generations
            end if
            if (ev%n_fevals - nfe0 >= budget) then
               res%status = STATUS_MAX_FEVALS
               exit generations
            end if
         end do generations
      end if

      x = xbest
      res%n_iter = min(gen, self%max_iter)
      if (self%polish .and. res%status /= STATUS_STOPPED_BY_USER) &
         call polish_point(self, ev, x, fbest)
      if (ev%stop_requested) res%status = STATUS_STOPPED_BY_USER
      res%f = fbest

   contains

      pure real(pr) function member(j, r) result(v)
         !! Component `j` of individual `r` of the population followed by
         !! the archive
         integer, intent(in) :: j, r
         if (r <= np) then
            v = pop(j, r)
         else
            v = arch(j, r - np)
         end if
      end function member

      subroutine add_to_archive(p)
         real(pr), intent(in) :: p(:)
         if (na_max < 1) return
         if (na < na_max) then
            na = na + 1
            arch(:, na) = p
         else
            arch(:, rng%integer(1, na)) = p
         end if
      end subroutine add_to_archive
   end subroutine lshade_solve
end module ForTimize__global_lshade
