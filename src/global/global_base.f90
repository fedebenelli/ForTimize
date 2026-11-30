module ForTimize__global_base
   !! Common settings and helpers of the global optimizers.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_INVALID_INPUT, &
      STATUS_NOT_RUN
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use ForTimize__minimize, only: default_optimizer
   use ForTimize__random, only: RandomStream
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private

   public :: GlobalOptimizer, global_capabilities, finite_bounds, &
      latin_hypercube, polish_point, sort_index

   type, abstract, extends(Optimizer) :: GlobalOptimizer
      !! Base of the stochastic global optimizers. They need finite bounds
      !! `lb <= x <= ub`, which define the search region. The initial `x` is
      !! used as one of the starting points.
      integer :: seed = 42
         !! Seed of the random stream. A fixed seed gives reproducible
         !! results; change it to get a different run.
      logical :: polish = .true.
         !! Refine the best point with a local optimizer at the end
         !! (not used by `MultiStart`, which always runs `local`)
      class(Optimizer), allocatable :: local
         !! Local optimizer for the refinement. If it is not allocated, the
         !! one chosen by `default_optimizer` is used.
   contains
      procedure :: capabilities => global_capabilities
   end type GlobalOptimizer

contains

   function global_capabilities(self) result(caps)
      class(GlobalOptimizer), intent(in) :: self
      type(Capabilities) :: caps
      caps%bounds = .true.
      caps%requires_bounds = .true.
   end function global_capabilities

   logical function finite_bounds(ev, res) result(ok)
      !! Check that all bounds are finite; set an error in `res` otherwise.
      type(Evaluator), intent(in) :: ev
      type(OptimizeResult), intent(in out) :: res
      ok = all(ieee_is_finite(ev%prob%lb)) .and. all(ieee_is_finite(ev%prob%ub))
      if (.not. ok) then
         res%status = STATUS_INVALID_INPUT
         res%message = "Global optimizers need finite bounds"
      end if
   end function finite_bounds

   function latin_hypercube(rng, lb, ub, m) result(pts)
      !! `m` points in `[lb, ub]` (one per column), stratified so that every
      !! coordinate has exactly one point in each of `m` equal intervals.
      type(RandomStream), intent(in out) :: rng
      real(pr), intent(in) :: lb(:), ub(:)
      integer, intent(in) :: m
      real(pr) :: pts(size(lb), m)
      integer :: i, k, perm(m)
      do i = 1, size(lb)
         perm = rng%permutation(m)
         do k = 1, m
            pts(i, k) = lb(i) + (ub(i) - lb(i)) * (perm(k) - rng%uniform()) / m
         end do
      end do
   end function latin_hypercube

   recursive subroutine polish_point(self, ev, x, fx)
      !! Run the local optimizer from `x` within the remaining evaluation
      !! budget, and keep its point if it is better. The local run does not
      !! call the problem's `monitor`.
      class(GlobalOptimizer), intent(in) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      real(pr), intent(in out) :: fx

      class(Optimizer), allocatable :: loc
      type(OptimizeResult) :: r
      real(pr) :: xl(size(x))

      if (ev%stop_requested .or. ev%exhausted()) return

      if (allocated(self%local)) then
         allocate (loc, source=self%local)
      else
         call default_optimizer(ev%prob, size(x), loc)
      end if
      loc%max_fevals = min(loc%max_fevals, ev%max_fevals - ev%n_fevals)

      xl = x
      call loc%minimize(ev%prob, xl, r, monitor=.false.)
      ev%n_fevals = ev%n_fevals + r%n_fevals
      ev%n_gevals = ev%n_gevals + r%n_gevals
      if (r%status == STATUS_INVALID_INPUT .or. r%status == STATUS_NOT_RUN) return
      if (r%f < fx) then
         x = xl
         fx = r%f
      end if
   end subroutine polish_point

   pure function sort_index(f) result(idx)
      !! Indices that sort `f` in increasing order (insertion sort)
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
end module ForTimize__global_base
