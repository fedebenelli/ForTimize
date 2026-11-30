module ForTimize__global_direct
   !! DIRECT (DIviding RECTangles) and its locally biased form DIRECT-L.
   !!
   !! References:
   !!
   !! - D. R. Jones, C. D. Perttunen and B. E. Stuckman, Lipschitzian
   !!   optimization without the Lipschitz constant, Journal of Optimization
   !!   Theory and Applications 79 (1993) 157-181.
   !! - J. M. Gablonsky and C. T. Kelley, A locally-biased form of the DIRECT
   !!   algorithm, Journal of Global Optimization 21 (2001) 27-37.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__global_base, only: GlobalOptimizer, finite_bounds, &
      polish_point, sort_index
   implicit none
   private

   public :: DIRECT

   type, extends(GlobalOptimizer) :: DIRECT
      !! Deterministic global search: the box is divided into ever smaller
      !! rectangles, and at each iteration the "potentially optimal" ones
      !! (best value for some Lipschitz constant) are trisected. No random
      !! numbers are used (`seed` is ignored).
      !!
      !! With `locally_biased` (DIRECT-L, the default) the size of a
      !! rectangle is its longest side and only one rectangle per size is
      !! divided, which is more efficient for problems with few local
      !! minima. One iteration divides all the selected rectangles.
      !! Converges when the rectangle of the best point is smaller than
      !! `size_tol` (relative to the box); the best point is then refined
      !! by the local optimizer (`polish`). Otherwise it stops after
      !! `budget` evaluations.
      logical :: locally_biased = .true. !! DIRECT-L instead of DIRECT
      real(pr) :: epsilon = 1e-4_pr
         !! Jones' \(\epsilon\): minimum relative improvement required from
         !! a rectangle to be potentially optimal
      real(pr) :: size_tol = 1e-6_pr
         !! Longest side of the best rectangle (as a fraction of the box)
         !! at which the search stops
      integer :: budget = 0
         !! Maximum evaluations of the search; 0 means `min(max_fevals, 2000 n)`
   contains
      procedure :: solve => direct_solve
      procedure :: name => direct_name
   end type DIRECT

contains

   function direct_name(self) result(name)
      class(DIRECT), intent(in) :: self
      character(len=:), allocatable :: name
      if (self%locally_biased) then
         name = "DIRECT-L"
      else
         name = "DIRECT"
      end if
   end function direct_name

   recursive subroutine direct_solve(self, ev, x, res)
      class(DIRECT), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      real(pr), allocatable :: c(:, :), f(:), lb(:), ub(:), sz(:)
      integer, allocatable :: lev(:, :), sel(:)
      real(pr) :: xbest(size(x)), fbest, fx
      integer :: n, nr, iter, budget, nfe0, k, ibest

      if (.not. finite_bounds(ev, res)) return
      n = size(x)
      lb = ev%prob%lb
      ub = ev%prob%ub
      budget = self%budget
      if (budget <= 0) budget = min(ev%max_fevals, 2000 * n)
      nfe0 = ev%n_fevals

      allocate (c(n, 64), f(64), lev(n, 64))
      nr = 0
      res%status = STATUS_MAX_ITER
      res%n_iter = 0

      ! The initial point is evaluated too, so it can be returned or
      ! polished if it is the best
      xbest = x
      fbest = ev%f(x)

      call add_rect(spread(0.5_pr, 1, n), spread(0, 1, n), fx)
      if (res%status == STATUS_MAX_FEVALS) then
         call finish()
         return
      end if

      do iter = 1, self%max_iter
         call select_rects(sel)
         do k = 1, size(sel)
            call divide(sel(k))
            if (res%status == STATUS_MAX_FEVALS) exit
         end do
         res%n_iter = iter
         if (res%status == STATUS_MAX_FEVALS) exit
         if (ev%report(iter, xbest, fbest)) then
            res%status = STATUS_STOPPED_BY_USER
            exit
         end if
         ibest = minloc(f(:nr), 1)
         if (3._pr**(-minval(lev(:, ibest))) <= self%size_tol) then
            res%status = STATUS_CONVERGED
            exit
         end if
         if (ev%n_fevals - nfe0 >= budget) then
            res%status = STATUS_MAX_FEVALS
            exit
         end if
      end do
      call finish()

   contains

      subroutine finish()
         x = xbest
         if (self%polish .and. res%status /= STATUS_STOPPED_BY_USER) &
            call polish_point(self, ev, x, fbest)
         if (ev%stop_requested) res%status = STATUS_STOPPED_BY_USER
         res%f = fbest
      end subroutine finish

      recursive subroutine add_rect(center, levels, fval)
         !! Evaluate a new rectangle (center in the unit cube)
         real(pr), intent(in) :: center(:)
         integer, intent(in) :: levels(:)
         real(pr), intent(out) :: fval
         real(pr), allocatable :: tc(:, :), tf(:)
         integer, allocatable :: tl(:, :)
         real(pr) :: xp(n)

         fval = huge(1._pr)
         if (ev%exhausted() .or. ev%n_fevals - nfe0 >= budget) then
            res%status = STATUS_MAX_FEVALS
            return
         end if
         if (nr == size(f)) then
            allocate (tc(n, 2 * nr), tf(2 * nr), tl(n, 2 * nr))
            tc(:, :nr) = c
            tf(:nr) = f
            tl(:, :nr) = lev
            call move_alloc(tc, c)
            call move_alloc(tf, f)
            call move_alloc(tl, lev)
         end if
         xp = lb + center * (ub - lb)
         fval = ev%f(xp)
         nr = nr + 1
         c(:, nr) = center
         lev(:, nr) = levels
         f(nr) = fval
         if (fval < fbest) then
            fbest = fval
            xbest = xp
         end if
      end subroutine add_rect

      recursive subroutine divide(r)
         !! Trisect rectangle `r` along its longest sides, the side with the
         !! best sampled value first
         integer, intent(in) :: r
         integer, allocatable :: dims(:), order(:)
         real(pr), allocatable :: w(:), fp(:), fm(:)
         integer :: levels(n), i, j, nd
         real(pr) :: delta, center(n)

         dims = pack([(i, i = 1, n)], lev(:, r) == minval(lev(:, r)))
         nd = size(dims)
         allocate (w(nd), fp(nd), fm(nd))
         delta = 3._pr**(-(minval(lev(:, r)) + 1))
         center = c(:, r)
         levels = lev(:, r)

         ! Sample the two new centers along each longest side. The new
         ! rectangles are added with their final sizes below, so sample
         ! here first and add them afterwards.
         do j = 1, nd
            i = dims(j)
            fp(j) = sample(center, i, delta)
            if (res%status == STATUS_MAX_FEVALS) return
            fm(j) = sample(center, i, -delta)
            if (res%status == STATUS_MAX_FEVALS) return
            w(j) = min(fp(j), fm(j))
         end do
         order = sort_index(w)

         do j = 1, nd
            i = dims(order(j))
            levels(i) = levels(i) + 1
            call store(center, i, delta, levels, fp(order(j)))
            call store(center, i, -delta, levels, fm(order(j)))
         end do
         lev(:, r) = levels
      end subroutine divide

      recursive real(pr) function sample(center, i, d) result(fval)
         !! Evaluate the center shifted by `d` along `i`, without storing it
         real(pr), intent(in) :: center(:), d
         integer, intent(in) :: i
         real(pr) :: xp(n), cs(n)
         fval = huge(1._pr)
         if (ev%exhausted() .or. ev%n_fevals - nfe0 >= budget) then
            res%status = STATUS_MAX_FEVALS
            return
         end if
         cs = center
         cs(i) = cs(i) + d
         xp = lb + cs * (ub - lb)
         fval = ev%f(xp)
         if (fval < fbest) then
            fbest = fval
            xbest = xp
         end if
      end function sample

      subroutine store(center, i, d, levels, fval)
         !! Add an already evaluated rectangle
         real(pr), intent(in) :: center(:), d, fval
         integer, intent(in) :: i, levels(:)
         real(pr), allocatable :: tc(:, :), tf(:)
         integer, allocatable :: tl(:, :)
         if (nr == size(f)) then
            allocate (tc(n, 2 * nr), tf(2 * nr), tl(n, 2 * nr))
            tc(:, :nr) = c
            tf(:nr) = f
            tl(:, :nr) = lev
            call move_alloc(tc, c)
            call move_alloc(tf, f)
            call move_alloc(tl, lev)
         end if
         nr = nr + 1
         c(:, nr) = center
         c(i, nr) = c(i, nr) + d
         lev(:, nr) = levels
         f(nr) = fval
      end subroutine store

      subroutine select_rects(sel)
         !! Potentially optimal rectangles: lower-right convex hull of
         !! (size, value), with Jones' epsilon test
         integer, allocatable, intent(out) :: sel(:)
         real(pr), allocatable :: gsize(:), gf(:)
         integer, allocatable :: gidx(:), order(:), hull(:)
         real(pr) :: fmin, kmax
         integer :: i, j, l, ng, nh, start
         logical :: chosen

         sz = rect_size()
         order = sort_index(sz(:nr))

         ! Best rectangle of each size (ties: the first one)
         allocate (gsize(nr), gf(nr), gidx(nr))
         ng = 0
         do j = 1, nr
            i = order(j)
            if (ng > 0) then
               if (abs(sz(i) - gsize(ng)) <= 1e-13_pr * gsize(ng)) then
                  if (f(i) < gf(ng)) then
                     gf(ng) = f(i)
                     gidx(ng) = i
                  end if
                  cycle
               end if
            end if
            ng = ng + 1
            gsize(ng) = sz(i)
            gf(ng) = f(i)
            gidx(ng) = i
         end do

         ! Lower hull from the overall minimum to the largest size
         fmin = minval(gf(:ng))
         start = 0
         do j = 1, ng
            if (gf(j) <= fmin) start = j ! largest size achieving fmin
         end do
         allocate (hull(ng))
         nh = 0
         do j = start, ng
            do while (nh >= 2)
               ! Keep hull(nh) if it is not above the segment from
               ! hull(nh - 1) to j (points on the segment are potentially
               ! optimal too)
               if ((gsize(hull(nh)) - gsize(hull(nh - 1))) * (gf(j) - gf(hull(nh - 1))) &
                  - (gf(hull(nh)) - gf(hull(nh - 1))) * (gsize(j) - gsize(hull(nh - 1))) >= 0) exit
               nh = nh - 1
            end do
            nh = nh + 1
            hull(nh) = j
         end do

         allocate (sel(0))
         do j = 1, nh
            i = hull(j)
            if (j < nh) then
               kmax = (gf(hull(j + 1)) - gf(i)) / (gsize(hull(j + 1)) - gsize(i))
               chosen = gf(i) - kmax * gsize(i) <= fmin - self%epsilon * abs(fmin)
            else
               chosen = .true.
            end if
            if (chosen) then
               if (self%locally_biased) then
                  sel = [sel, gidx(i)]
               else
                  sel = [sel, pack([(l, l = 1, nr)], &
                     abs(sz(:nr) - gsize(i)) <= 1e-13_pr * gsize(i) .and. f(:nr) == gf(i))]
               end if
            end if
         end do
      end subroutine select_rects

      function rect_size() result(s)
         real(pr) :: s(nr)
         integer :: i
         do i = 1, nr
            if (self%locally_biased) then
               s(i) = 3._pr**(-minval(lev(:, i)))
            else
               s(i) = 0.5_pr * sqrt(sum(9._pr**(-lev(:, i))))
            end if
         end do
      end function rect_size
   end subroutine direct_solve
end module ForTimize__global_direct
