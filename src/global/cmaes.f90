module ForTimize__global_cmaes
   !! Covariance matrix adaptation evolution strategy (CMA-ES) with
   !! restarts of increasing population (IPOP-CMA-ES).
   !!
   !! References:
   !!
   !! - N. Hansen, The CMA evolution strategy: a tutorial, arXiv:1604.00772
   !!   (2016).
   !! - A. Auger and N. Hansen, A restart CMA evolution strategy with
   !!   increasing population size, IEEE Congress on Evolutionary
   !!   Computation (2005) 1769-1776.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_INVALID_INPUT, &
      STATUS_NOT_RUN
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Capabilities
   use ForTimize__random, only: RandomStream
   use ForTimize__linalg, only: symmetric_eigen
   use ForTimize__global_base, only: GlobalOptimizer, polish_point
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private

   public :: CMAES

   type, extends(GlobalOptimizer) :: CMAES
      !! CMA-ES samples a multivariate normal distribution and adapts its
      !! mean, step size and covariance matrix from the best samples. It is
      !! invariant to rotations and scaling of the search space, so it does
      !! well on ill-conditioned, non-separable problems.
      !!
      !! Each run ends when the values of the recent generations differ by
      !! less than `ftol` (relative), the distribution is smaller than
      !! `xtol`, or the covariance matrix degenerates. The search then
      !! restarts (up to `restarts` times) from a random point of the box,
      !! with the population multiplied by `popsize_factor` (IPOP), until a
      !! few runs in a row bring no improvement (`restart_patience`).
      !!
      !! Bounds are optional. With bounds, samples are reflected into the
      !! box before evaluation. One iteration is one generation; the
      !! iterations of all runs are counted.
      real(pr) :: sigma = 0
         !! Initial step size. 0 means `0.3 (ub - lb)` averaged over the
         !! variables, or `0.3 max(1, ||x||_inf)` without bounds.
      integer :: population = 0
         !! Initial population size; 0 means `4 + floor(3 ln n)`
      integer :: restarts = 9 !! Maximum number of restarts
      integer :: restart_patience = 2
         !! Stop restarting after this many consecutive runs that did not
         !! improve the best value by more than `ftol` (relative). Plain
         !! IPOP-CMA-ES always runs all `restarts`; set it to `restarts` for
         !! that behaviour.
      real(pr) :: popsize_factor = 2 !! Population growth at each restart
   contains
      procedure :: solve => cmaes_solve
      procedure :: capabilities => cmaes_capabilities
      procedure :: name => cmaes_name
   end type CMAES

contains

   function cmaes_name(self) result(name)
      class(CMAES), intent(in) :: self
      character(len=:), allocatable :: name
      name = "CMAES"
   end function cmaes_name

   function cmaes_capabilities(self) result(caps)
      class(CMAES), intent(in) :: self
      type(Capabilities) :: caps
      caps%bounds = .true.
   end function cmaes_capabilities

   recursive subroutine cmaes_solve(self, ev, x, res)
      class(CMAES), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(RandomStream) :: rng
      real(pr), allocatable :: lb(:), ub(:)
      real(pr) :: xbest(size(x)), fbest, x0(size(x)), sigma0
      real(pr) :: fprev
      integer :: n, lambda, run, iter, run_status, stalled
      logical :: bounded, any_converged

      n = size(x)
      bounded = ev%prob%has_bounds()
      if (bounded) then
         lb = ev%prob%lb
         ub = ev%prob%ub
         if (.not. (all(ieee_is_finite(lb)) .and. all(ieee_is_finite(ub)))) then
            res%status = STATUS_INVALID_INPUT
            res%message = "CMAES: bounds must be finite"
            return
         end if
      end if

      sigma0 = self%sigma
      if (sigma0 <= 0) then
         if (bounded) then
            sigma0 = 0.3_pr * sum(ub - lb) / n
         else
            sigma0 = 0.3_pr * max(1._pr, maxval(abs(x)))
         end if
      end if
      if (sigma0 <= 0) sigma0 = 1

      lambda = self%population
      if (lambda <= 0) lambda = 4 + int(3 * log(real(n, pr)))
      lambda = max(lambda, 2)

      call rng%seed(self%seed)
      xbest = x
      fbest = huge(1._pr)
      iter = 0
      x0 = x

      any_converged = .false.
      res%status = STATUS_NOT_RUN
      stalled = 0
      do run = 0, max(self%restarts, 0)
         fprev = fbest
         call one_run(x0, lambda, run_status)
         select case (run_status)
          case (STATUS_STOPPED_BY_USER, STATUS_MAX_FEVALS)
            res%status = run_status
            exit
          case (STATUS_CONVERGED)
            any_converged = .true.
         end select
         if (iter >= self%max_iter) then
            res%status = STATUS_MAX_ITER
            exit
         end if
         if (run > 0) then
            if (fprev - fbest > self%ftol * (1 + abs(fbest))) then
               stalled = 0
            else
               stalled = stalled + 1
               if (stalled >= self%restart_patience) exit
            end if
         end if
         ! IPOP restart from a random point with a larger population
         lambda = max(lambda + 1, int(lambda * self%popsize_factor))
         if (bounded) then
            x0 = rng%uniform_in(lb, ub)
         else
            x0 = x
         end if
      end do
      if (res%status == STATUS_NOT_RUN) then
         if (any_converged) then
            res%status = STATUS_CONVERGED
         else
            res%status = STATUS_MAX_ITER
         end if
      end if

      x = xbest
      res%n_iter = iter
      if (self%polish .and. res%status /= STATUS_STOPPED_BY_USER) &
         call polish_point(self, ev, x, fbest)
      if (ev%stop_requested) res%status = STATUS_STOPPED_BY_USER
      res%f = fbest

   contains

      recursive subroutine one_run(xstart, lambda, status)
         !! One CMA-ES run from `xstart` with population `lambda`.
         real(pr), intent(in) :: xstart(:)
         integer, intent(in) :: lambda
         integer, intent(out) :: status

         real(pr) :: mean(n), mold(n), ps(n), pc(n), d(n), b(n, n), c(n, n)
         real(pr) :: invsqrtc(n, n), yw(n), sigma, chin, mueff, cc, cs, c1, cmu
         real(pr) :: damps, hsig, fgen
         real(pr), allocatable :: weights(:), z(:, :), y(:, :), xs(:, :), fit(:)
         real(pr), allocatable :: history(:)
         integer, allocatable :: idx(:)
         integer :: mu, k, i, gen, eigen_gen, max_gen, hist_len, n_hist

         mu = lambda / 2
         allocate (weights(mu), z(n, lambda), y(n, lambda), xs(n, lambda))
         allocate (fit(lambda), idx(lambda))
         do i = 1, mu
            weights(i) = log(mu + 0.5_pr) - log(real(i, pr))
         end do
         weights = weights / sum(weights)
         mueff = 1 / sum(weights**2)

         cc = (4 + mueff / n) / (n + 4 + 2 * mueff / n)
         cs = (mueff + 2) / (n + mueff + 5)
         c1 = 2 / ((n + 1.3_pr)**2 + mueff)
         cmu = min(1 - c1, 2 * (mueff - 2 + 1 / mueff) / ((n + 2)**2 + mueff))
         damps = 1 + 2 * max(0._pr, sqrt((mueff - 1) / (n + 1)) - 1) + cs
         chin = sqrt(real(n, pr)) * (1 - 1._pr / (4 * n) + 1._pr / (21 * n**2))

         mean = xstart
         sigma = sigma0
         ps = 0
         pc = 0
         c = 0
         b = 0
         do i = 1, n
            c(i, i) = 1
            b(i, i) = 1
         end do
         d = 1
         invsqrtc = c
         eigen_gen = 0
         max_gen = 100 + int(150 * (n + 3)**2 / sqrt(real(lambda, pr)))
         hist_len = 10 + int(30._pr * n / lambda)
         allocate (history(hist_len))
         n_hist = 0
         status = STATUS_MAX_ITER

         do gen = 1, max_gen
            ! Sample and evaluate the population
            do k = 1, lambda
               if (ev%exhausted()) then
                  status = STATUS_MAX_FEVALS
                  return
               end if
               do i = 1, n
                  z(i, k) = rng%normal()
               end do
               y(:, k) = matmul(b, d * z(:, k))
               xs(:, k) = mean + sigma * y(:, k)
               fit(k) = ev%f(phenotype(xs(:, k)))
               if (fit(k) < fbest) then
                  fbest = fit(k)
                  xbest = phenotype(xs(:, k))
               end if
            end do
            idx = sort_index(fit)

            ! Recombination
            mold = mean
            mean = matmul(xs(:, idx(:mu)), weights)
            yw = (mean - mold) / sigma

            ! Step size control
            ps = (1 - cs) * ps + sqrt(cs * (2 - cs) * mueff) * matmul(invsqrtc, yw)
            hsig = 0
            if (norm2(ps) / sqrt(1 - (1 - cs)**(2 * gen)) / chin < 1.4_pr + 2._pr / (n + 1)) &
               hsig = 1

            ! Covariance matrix adaptation
            pc = (1 - cc) * pc + hsig * sqrt(cc * (2 - cc) * mueff) * yw
            c = (1 - c1 - cmu) * c + c1 * (spread(pc, 2, n) * spread(pc, 1, n) &
               + (1 - hsig) * cc * (2 - cc) * c)
            do i = 1, mu
               c = c + cmu * weights(i) * spread(y(:, idx(i)), 2, n) * spread(y(:, idx(i)), 1, n)
            end do
            sigma = sigma * exp((cs / damps) * (norm2(ps) / chin - 1))

            ! Decompose C = B diag(d**2) B^T, lazily
            if (gen - eigen_gen > lambda / (c1 + cmu) / n / 10) then
               eigen_gen = gen
               c = 0.5_pr * (c + transpose(c))
               call symmetric_eigen(c, d, b)
               if (any(d <= 0) .or. maxval(d) > 1e14_pr * minval(d)) then
                  ! Degenerate covariance: this run is over
                  status = STATUS_CONVERGED
                  iter = iter + 1
                  return
               end if
               d = sqrt(d)
               invsqrtc = matmul(b, spread(1 / d, 2, n) * transpose(b))
            end if

            iter = iter + 1
            if (ev%report(iter, xbest, fbest)) then
               status = STATUS_STOPPED_BY_USER
               return
            end if
            if (iter >= self%max_iter) then
               status = STATUS_MAX_ITER
               return
            end if

            ! Termination of the run
            fgen = fit(idx(1))
            n_hist = n_hist + 1
            history(modulo(n_hist - 1, hist_len) + 1) = fgen
            if (n_hist >= hist_len) then
               if (max(maxval(history), maxval(fit)) - min(minval(history), minval(fit)) &
                  <= self%ftol * (1 + abs(fbest))) then
                  status = STATUS_CONVERGED
                  return
               end if
            end if
            if (sigma * max(maxval(abs(pc)), maxval(sqrt(diag(c)))) <= self%xtol) then
               status = STATUS_CONVERGED
               return
            end if
            ! No effect of a step along any coordinate
            if (all(mean == mean + 0.2_pr * sigma * sqrt(diag(c)))) then
               status = STATUS_CONVERGED
               return
            end if
         end do
      end subroutine one_run

      pure function phenotype(g) result(p)
         !! Point of the box for an internal point: reflected at the bounds
         real(pr), intent(in) :: g(:)
         real(pr) :: p(size(g)), w, r
         integer :: i
         p = g
         if (.not. bounded) return
         do i = 1, n
            w = ub(i) - lb(i)
            if (w <= 0) then
               p(i) = lb(i)
               cycle
            end if
            r = modulo(g(i) - lb(i), 2 * w)
            if (r > w) r = 2 * w - r
            p(i) = lb(i) + r
         end do
      end function phenotype
   end subroutine cmaes_solve

   pure function diag(a) result(v)
      real(pr), intent(in) :: a(:, :)
      real(pr) :: v(size(a, 1))
      integer :: i
      do i = 1, size(a, 1)
         v(i) = a(i, i)
      end do
   end function diag

   pure function sort_index(f) result(idx)
      !! Indices that sort `f` in increasing order (insertion sort; the
      !! populations are small).
      real(pr), intent(in) :: f(:)
      integer :: idx(size(f))
      integer :: i, j, k
      idx = [(i, i = 1, size(f))]
      do i = 2, size(f)
         k = idx(i)
         j = i - 1
         do while (j >= 1)
            if (f(idx(j)) <= f(k)) exit
            idx(j + 1) = idx(j)
            j = j - 1
         end do
         idx(j + 1) = k
      end do
   end function sort_index
end module ForTimize__global_cmaes
