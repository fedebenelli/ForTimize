module ForTimize__global_particle_swarm
   !! Particle swarm optimization.
   !!
   !! References:
   !!
   !! - J. Kennedy and R. Eberhart, Particle swarm optimization, Proceedings
   !!   of ICNN'95 - International Conference on Neural Networks 4 (1995)
   !!   1942-1948.
   !! - M. Clerc and J. Kennedy, The particle swarm - explosion, stability,
   !!   and convergence in a multidimensional complex space, IEEE
   !!   Transactions on Evolutionary Computation 6 (2002) 58-73.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__random, only: RandomStream
   use ForTimize__global_base, only: GlobalOptimizer, finite_bounds, &
      latin_hypercube, polish_point
   implicit none
   private

   public :: ParticleSwarm

   type, extends(GlobalOptimizer) :: ParticleSwarm
      !! Global-best particle swarm with the constriction coefficients of
      !! Clerc and Kennedy. Particles start on a Latin hypercube sample
      !! (one of them at the initial `x`); a particle that leaves the box
      !! stops at the bound.
      !!
      !! One iteration moves every particle once. Converges when the best
      !! value has not decreased by more than `ftol * (1 + |f|)` for
      !! `patience` iterations.
      integer :: swarm_size = 40 !! Number of particles
      real(pr) :: inertia = 0.7298_pr !! Inertia weight \(w\)
      real(pr) :: cognitive = 1.49618_pr
         !! Attraction \(c_1\) to the particle's own best point
      real(pr) :: social = 1.49618_pr
         !! Attraction \(c_2\) to the swarm's best point
      real(pr) :: max_velocity = 0.2_pr
         !! Largest step per iteration, as a fraction of `ub - lb`
      integer :: patience = 50
         !! Iterations without improvement before stopping
   contains
      procedure :: solve => pso_solve
      procedure :: name => pso_name
   end type ParticleSwarm

contains

   function pso_name(self) result(name)
      class(ParticleSwarm), intent(in) :: self
      character(len=:), allocatable :: name
      name = "ParticleSwarm"
   end function pso_name

   recursive subroutine pso_solve(self, ev, x, res)
      class(ParticleSwarm), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(RandomStream) :: rng
      real(pr), allocatable :: pos(:, :), vel(:, :), pbest(:, :), fpbest(:)
      real(pr), allocatable :: lb(:), ub(:), vmax(:)
      real(pr) :: gbest(size(x)), fgbest, fx, last
      integer :: n, np, i, j, iter, stall

      if (.not. finite_bounds(ev, res)) return

      n = size(x)
      np = max(self%swarm_size, 2)
      lb = ev%prob%lb
      ub = ev%prob%ub
      vmax = self%max_velocity * (ub - lb)

      call rng%seed(self%seed)
      pos = latin_hypercube(rng, lb, ub, np)
      pos(:, 1) = x
      allocate (vel(n, np), fpbest(np))
      do i = 1, np
         do j = 1, n
            vel(j, i) = vmax(j) * (2 * rng%uniform() - 1)
         end do
      end do
      pbest = pos
      fpbest = huge(1._pr)
      gbest = x
      fgbest = huge(1._pr)

      res%status = STATUS_MAX_ITER
      iter = 0
      do i = 1, np
         if (ev%exhausted()) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if
         fpbest(i) = ev%f(pos(:, i))
         if (fpbest(i) < fgbest) then
            fgbest = fpbest(i)
            gbest = pos(:, i)
         end if
      end do

      stall = 0
      last = fgbest
      if (res%status /= STATUS_MAX_FEVALS) then
         iterations: do iter = 1, self%max_iter
            do i = 1, np
               if (ev%exhausted()) then
                  res%status = STATUS_MAX_FEVALS
                  exit iterations
               end if
               do j = 1, n
                  vel(j, i) = self%inertia * vel(j, i) &
                     + self%cognitive * rng%uniform() * (pbest(j, i) - pos(j, i)) &
                     + self%social * rng%uniform() * (gbest(j) - pos(j, i))
                  vel(j, i) = max(-vmax(j), min(vmax(j), vel(j, i)))
                  pos(j, i) = pos(j, i) + vel(j, i)
                  if (pos(j, i) < lb(j) .or. pos(j, i) > ub(j)) then
                     pos(j, i) = max(lb(j), min(ub(j), pos(j, i)))
                     vel(j, i) = 0
                  end if
               end do
               fx = ev%f(pos(:, i))
               if (fx < fpbest(i)) then
                  fpbest(i) = fx
                  pbest(:, i) = pos(:, i)
                  if (fx < fgbest) then
                     fgbest = fx
                     gbest = pos(:, i)
                  end if
               end if
            end do

            if (ev%report(iter, gbest, fgbest)) then
               res%status = STATUS_STOPPED_BY_USER
               exit iterations
            end if
            if (last - fgbest > self%ftol * (1 + abs(fgbest))) then
               stall = 0
               last = fgbest
            else
               stall = stall + 1
               if (stall >= self%patience) then
                  res%status = STATUS_CONVERGED
                  exit iterations
               end if
            end if
         end do iterations
      end if

      x = gbest
      res%n_iter = min(iter, self%max_iter)
      if (self%polish .and. res%status /= STATUS_STOPPED_BY_USER) &
         call polish_point(self, ev, x, fgbest)
      if (ev%stop_requested) res%status = STATUS_STOPPED_BY_USER
      res%f = fgbest
   end subroutine pso_solve
end module ForTimize__global_particle_swarm
