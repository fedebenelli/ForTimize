module ForTimize__derivative_free_praxis
   !! Brent's principal axis method (PRAXIS).
   !!
   !! Adapted from John Burkardt's Fortran 90 version of Brent's code (MIT
   !! license), reworked to evaluate through the `Evaluator`, keep its state
   !! in a local object (reentrant), use a seeded random stream, and report
   !! failures through the status instead of stopping.
   !!
   !! Reference: R. P. Brent, Algorithms for Minimization without
   !! Derivatives, Prentice-Hall (1973), chapter 7. Reprinted by Dover (2002).
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_SOLVER_FAILED, &
      STATUS_NOT_RUN
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   use ForTimize__random, only: RandomStream
   implicit none
   private

   public :: Praxis

   type, extends(Optimizer) :: Praxis
      !! Principal axis method: Powell's conjugate directions with Brent's
      !! safeguarded line searches, periodic reorthogonalization of the
      !! directions by a singular value decomposition, random steps out of
      !! resolution valleys and quadratic extrapolation along curved
      !! valleys. Unconstrained, no derivatives.
      !!
      !! One iteration is one cycle of line searches. Converges when the
      !! steps are below `xtol + sqrt(eps) * ||x||` for `patience`
      !! consecutive iterations.
      real(pr) :: step = 1
         !! Maximum step length; about the distance from the initial guess
         !! to the minimum
      integer :: patience = 1
         !! Iterations without a significant step before stopping (Brent:
         !! 1 is usually enough, 4 is very cautious)
      logical :: ill_conditioned = .false.
         !! The problem is known to be ill conditioned
      real(pr) :: scaling = 1
         !! Bound on the axis scaling; set about 10 if the variables are
         !! badly scaled
      integer :: seed = 42 !! Seed of the random steps
   contains
      procedure :: solve => praxis_solve
      procedure :: capabilities => praxis_capabilities
      procedure :: name => praxis_name
   end type Praxis

   type :: State
      !! Data shared by the line searches of one run
      integer :: n
      real(pr), allocatable :: v(:, :) !! Search directions (columns)
      real(pr), allocatable :: q0(:), q1(:) !! Points for the extrapolation
      real(pr), allocatable :: xbest(:) !! Best point evaluated
      real(pr) :: fbest = huge(1._pr)
      real(pr) :: qa = 0, qb = 0, qc = 0, qd0 = 0, qd1 = 0
      real(pr) :: dmin, ldt, fx, h, t
      integer :: nl = 0 !! Number of line searches
      logical :: stop = .false.
      integer :: status = STATUS_NOT_RUN
   end type State

   real(pr), parameter :: machep = epsilon(1._pr)
   real(pr), parameter :: small = machep**2
   real(pr), parameter :: vsmall = small**2
   real(pr), parameter :: large = 1 / small
   real(pr), parameter :: vlarge = 1 / vsmall
   real(pr), parameter :: m2 = sqrt(machep)
   real(pr), parameter :: m4 = sqrt(m2)

contains

   function praxis_name(self) result(name)
      class(Praxis), intent(in) :: self
      character(len=:), allocatable :: name
      name = "Praxis"
   end function praxis_name

   function praxis_capabilities(self) result(caps)
      class(Praxis), intent(in) :: self
      type(Capabilities) :: caps
      caps = Capabilities()
   end function praxis_capabilities

   recursive subroutine praxis_solve(self, ev, x, res)
      class(Praxis), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      type(State) :: st
      type(RandomStream) :: rng
      real(pr), allocatable :: d(:), y(:), z(:)
      real(pr) :: d2, df, dn, dni, f1, ldfac, lds, qf1, s, sf, sl, t2, value, scbd
      integer :: n, i, j, k, k2, kl, kt, iter
      logical :: illc, fk, failed

      n = size(x)
      st%n = n
      allocate (st%v(n, n), st%q0(n), st%q1(n), d(n), y(n), z(n))
      st%xbest = x
      call rng%seed(self%seed)

      scbd = max(self%scaling, 1._pr)
      illc = self%ill_conditioned
      if (illc) then
         ldfac = 0.1_pr
      else
         ldfac = 0.01_pr
      end if

      kt = 0
      iter = 0
      st%fx = evaluate(st, ev, x)
      qf1 = st%fx
      st%t = small + abs(self%xtol)
      t2 = st%t
      st%dmin = small
      st%h = max(self%step, 100 * st%t)
      st%ldt = st%h
      st%v = 0
      do i = 1, n
         st%v(i, i) = 1
      end do
      d = 0
      st%q0 = x
      st%q1 = x
      z = 0

      if (n == 1) then
         call one_dimensional()
         call finish()
         return
      end if

      main: do
         if (st%stop) exit main
         sf = d(1)
         d(1) = 0

         ! Minimize along the first direction
         d2 = d(1)
         s = 0
         value = st%fx
         fk = .false.
         call minny(st, ev, 1, 2, d2, s, value, fk, x)
         d(1) = d2
         if (s <= 0) st%v(:, 1) = -st%v(:, 1)
         if (sf <= 0.9_pr * d(1) .or. d(1) <= 0.9_pr * sf) d(2:n) = 0

         inner: do k = 2, n
            y = x
            sf = st%fx
            if (kt > 0) illc = .true.

            do
               kl = k
               df = 0
               ! A random step, to get out of resolution valleys
               if (illc) then
                  do i = 1, n
                     s = (0.1_pr * st%ldt + t2 * 10._pr**kt) * (rng%uniform() - 0.5_pr)
                     z(i) = s
                     x = x + s * st%v(:, i)
                  end do
                  st%fx = evaluate(st, ev, x)
               end if

               ! Minimize along the "non-conjugate" directions k, ..., n
               do k2 = k, n
                  sl = st%fx
                  d2 = d(k2)
                  s = 0
                  value = st%fx
                  fk = .false.
                  call minny(st, ev, k2, 2, d2, s, value, fk, x)
                  d(k2) = d2
                  if (illc) then
                     s = d(k2) * (s + z(k2))**2
                  else
                     s = sl - st%fx
                  end if
                  if (df <= s) then
                     df = s
                     kl = k2
                  end if
               end do

               ! Without much improvement, retry with random steps
               if (illc) exit
               if (abs(100 * machep * st%fx) <= df) exit
               illc = .true.
            end do

            ! Minimize along the "conjugate" directions 1, ..., k - 1
            do k2 = 1, k - 1
               d2 = d(k2)
               s = 0
               value = st%fx
               fk = .false.
               call minny(st, ev, k2, 2, d2, s, value, fk, x)
               d(k2) = d2
            end do

            f1 = st%fx
            st%fx = sf
            y = x - y
            x = x - y
            lds = norm2(y)

            ! Replace direction kl by the normalized (new x - old x)
            if (small < lds) then
               do j = kl - 1, k, -1
                  st%v(:, j + 1) = st%v(:, j)
                  d(j + 1) = d(j)
               end do
               d(k) = 0
               st%v(:, k) = y / lds
               d2 = d(k)
               value = f1
               fk = .true.
               call minny(st, ev, k, 4, d2, lds, value, fk, x)
               d(k) = d2
               if (lds <= 0) then
                  lds = -lds
                  st%v(:, k) = -st%v(:, k)
               end if
            end if

            st%ldt = max(ldfac * st%ldt, lds)
            t2 = m2 * norm2(x) + st%t
            if (st%stop) exit main

            iter = iter + 1
            if (ev%report(iter, st%xbest, st%fbest)) then
               st%status = STATUS_STOPPED_BY_USER
               exit main
            end if

            ! Has the step since the start of the inner loop exceeded half
            ! the tolerance?
            if (0.5_pr * t2 < st%ldt) kt = -1
            kt = kt + 1
            if (self%patience < kt) then
               st%status = STATUS_CONVERGED
               exit main
            end if
            if (iter >= self%max_iter) then
               st%status = STATUS_MAX_ITER
               exit main
            end if
         end do inner

         ! Quadratic extrapolation, in case we are in a curved valley
         call quad(st, ev, x, qf1)
         if (st%stop) exit main

         d = 1 / sqrt(d)
         dn = maxval(d)
         do j = 1, n
            st%v(:, j) = (d(j) / dn) * st%v(:, j)
         end do

         ! Scale the axes to try to reduce the condition number
         if (scbd > 1) then
            do i = 1, n
               z(i) = max(m4, norm2(st%v(i, :)))
            end do
            s = minval(z)
            do i = 1, n
               sl = s / z(i)
               z(i) = 1 / sl
               if (scbd < z(i)) then
                  sl = 1 / scbd
                  z(i) = scbd
               end if
               st%v(i, :) = sl * st%v(i, :)
            end do
         end if

         ! New set of orthogonal directions from the singular value
         ! decomposition, without squaring the condition number
         st%v = transpose(st%v)
         call minfit(n, vsmall, st%v, d, failed)
         if (failed) then
            st%status = STATUS_SOLVER_FAILED
            exit main
         end if

         if (scbd > 1) then
            do i = 1, n
               st%v(i, :) = z(i) * st%v(i, :)
            end do
            do i = 1, n
               s = norm2(st%v(:, i))
               d(i) = s * d(i)
               st%v(:, i) = st%v(:, i) / s
            end do
         end if

         do i = 1, n
            dni = dn * d(i)
            if (large < dni) then
               d(i) = vsmall
            else if (dni < small) then
               d(i) = vlarge
            else
               d(i) = 1 / dni**2
            end if
         end do

         call svsort(d, st%v)
         st%dmin = max(d(n), small)
         illc = st%dmin < m2 * d(1)
      end do main

      call finish()

   contains

      subroutine one_dimensional()
         !! For n = 1, PRAXIS reduces to repeated safeguarded line searches
         do
            d2 = d(1)
            s = 0
            value = st%fx
            fk = .false.
            call minny(st, ev, 1, 2, d2, s, value, fk, x)
            d(1) = d2
            if (st%stop) return
            iter = iter + 1
            if (ev%report(iter, st%xbest, st%fbest)) then
               st%status = STATUS_STOPPED_BY_USER
               return
            end if
            st%ldt = max(ldfac * st%ldt, abs(s))
            t2 = m2 * norm2(x) + st%t
            if (abs(s) <= 0.5_pr * t2) then
               kt = kt + 1
            else
               kt = 0
            end if
            if (self%patience < kt) then
               st%status = STATUS_CONVERGED
               return
            end if
            if (iter >= self%max_iter) then
               st%status = STATUS_MAX_ITER
               return
            end if
         end do
      end subroutine one_dimensional

      subroutine finish()
         x = st%xbest
         res%f = st%fbest
         res%n_iter = iter
         res%status = st%status
      end subroutine finish
   end subroutine praxis_solve

   recursive function evaluate(st, ev, x) result(fx)
      !! Objective at `x`, keeping track of the best point. Returns `huge`
      !! without evaluating once the budget is used up.
      type(State), intent(in out) :: st
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in) :: x(:)
      real(pr) :: fx
      fx = huge(1._pr)
      if (st%stop) return
      if (ev%exhausted()) then
         st%stop = .true.
         st%status = STATUS_MAX_FEVALS
         return
      end if
      fx = ev%f(x)
      if (fx < st%fbest) then
         st%fbest = fx
         st%xbest = x
      end if
   end function evaluate

   recursive function flin(st, ev, jsearch, l, x) result(fv)
      !! Objective along direction `jsearch` (a column of `v`), or along the
      !! parabolic curve through `q0`, `x` and `q1` if `jsearch < 1`.
      type(State), intent(in out) :: st
      type(Evaluator), intent(in out) :: ev
      integer, intent(in) :: jsearch
      real(pr), intent(in) :: l
      real(pr), intent(in) :: x(:)
      real(pr) :: fv
      real(pr) :: t(st%n)
      if (jsearch >= 1) then
         t = x + l * st%v(:, jsearch)
      else
         st%qa = l * (l - st%qd1) / (st%qd0 + st%qd1) / st%qd0
         st%qb = -(l + st%qd0) * (l - st%qd1) / st%qd1 / st%qd0
         st%qc = (l + st%qd0) * l / st%qd1 / (st%qd0 + st%qd1)
         t = st%qa * st%q0 + st%qb * x + st%qc * st%q1
      end if
      fv = evaluate(st, ev, t)
   end function flin

   recursive subroutine minny(st, ev, jsearch, nits, d2, x1, f1, fk, x)
      !! Safeguarded parabolic line search along `jsearch` (see `flin`).
      !!
      !! `d2` is an estimate of half the second derivative along the line
      !! (zero if unknown), `x1` and `f1` a trial step and its value (used if
      !! `fk`). On exit `x1` is the step taken, `d2` the updated estimate,
      !! `st%fx` the value at the new point and `x` is moved along the
      !! direction.
      type(State), intent(in out) :: st
      type(Evaluator), intent(in out) :: ev
      integer, intent(in) :: jsearch, nits
      real(pr), intent(in out) :: d2, x1, f1
      logical, intent(in) :: fk
      real(pr), intent(in out) :: x(:)

      real(pr) :: d1, f0, f2, fm, s, sf1, sx1, t2, temp, x2, xm
      integer :: k
      logical :: dz, ok

      if (st%stop) return
      sf1 = f1
      sx1 = x1
      k = 0
      xm = 0
      fm = st%fx
      f0 = st%fx
      dz = d2 < machep

      ! Find the step size
      s = norm2(x)
      if (dz) then
         temp = st%dmin
      else
         temp = d2
      end if
      t2 = m4 * sqrt(abs(st%fx) / temp + s * st%ldt) + m2 * st%ldt
      s = m4 * s + st%t
      if (dz .and. s < t2) t2 = s
      t2 = max(t2, small)
      t2 = min(t2, 0.01_pr * st%h)

      if (fk .and. f1 <= fm) then
         xm = x1
         fm = f1
      end if
      if (.not. fk .or. abs(x1) < t2) then
         x1 = sign(t2, x1)
         f1 = flin(st, ev, jsearch, x1, x)
         if (st%stop) return
      end if
      if (f1 <= fm) then
         xm = x1
         fm = f1
      end if

      ! Evaluate at a second point and estimate the second derivative
      do
         if (dz) then
            if (f1 <= f0) then
               x2 = 2 * x1
            else
               x2 = -x1
            end if
            f2 = flin(st, ev, jsearch, x2, x)
            if (st%stop) return
            if (f2 <= fm) then
               xm = x2
               fm = f2
            end if
            d2 = (x2 * (f1 - f0) - x1 * (f2 - f0)) / ((x1 * x2) * (x1 - x2))
         end if

         ! Predict the minimum
         d1 = (f1 - f0) / x1 - x1 * d2
         dz = .true.
         if (d2 <= small) then
            if (d1 >= 0) then
               x2 = -st%h
            else
               x2 = st%h
            end if
         else
            x2 = (-0.5_pr * d1) / d2
         end if
         if (st%h < abs(x2)) x2 = sign(st%h, x2)

         ! Evaluate at the predicted minimum
         ok = .true.
         do
            f2 = flin(st, ev, jsearch, x2, x)
            if (st%stop) return
            if (nits <= k .or. f2 <= f0) exit
            k = k + 1
            if (f0 < f1 .and. 0 < x1 * x2) then
               ok = .false.
               exit
            end if
            x2 = 0.5_pr * x2
         end do
         if (ok) exit
      end do

      ! Increment the line search counter
      st%nl = st%nl + 1
      if (fm < f2) then
         x2 = xm
      else
         fm = f2
      end if

      ! Get a new estimate of the second derivative
      if (small < abs(x2 * (x2 - x1))) then
         d2 = (x2 * (f1 - f0) - x1 * (fm - f0)) / ((x1 * x2) * (x1 - x2))
      else if (k > 0) then
         d2 = 0
      end if
      d2 = max(d2, small)

      x1 = x2
      st%fx = fm
      if (sf1 < st%fx) then
         st%fx = sf1
         x1 = sx1
      end if

      ! Update x for a linear search
      if (jsearch >= 1) x = x + x1 * st%v(:, jsearch)
   end subroutine minny

   recursive subroutine quad(st, ev, x, qf1)
      !! Search along the parabolic curve through the last three points
      !! (quadratic extrapolation in curved valleys).
      type(State), intent(in out) :: st
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      real(pr), intent(in out) :: qf1

      real(pr) :: l, s, temp, value, tmp(size(x))

      temp = st%fx
      st%fx = qf1
      qf1 = temp
      tmp = x
      x = st%q1
      st%q1 = tmp
      st%qd1 = norm2(x - st%q1)
      l = st%qd1
      s = 0

      if (st%qd0 <= 0 .or. st%qd1 <= 0 .or. st%nl < 3 * st%n * st%n) then
         st%fx = qf1
         st%qa = 0
         st%qb = 0
         st%qc = 1
      else
         value = qf1
         call minny(st, ev, -1, 2, s, l, value, .true., x)
         st%qa = l * (l - st%qd1) / (st%qd0 + st%qd1) / st%qd0
         st%qb = -(l + st%qd0) * (l - st%qd1) / st%qd1 / st%qd0
         st%qc = (l + st%qd0) * l / st%qd1 / (st%qd0 + st%qd1)
      end if

      st%qd0 = st%qd1
      tmp = st%q0
      st%q0 = x
      x = st%qa * tmp + st%qb * x + st%qc * st%q1
   end subroutine quad

   subroutine minfit(n, tol, a, q, failed)
      !! Singular value decomposition `a = U diag(q) V^T` by Householder
      !! bidiagonalization and the QR algorithm (Golub and Reinsch). On exit
      !! `a` holds `V`.
      integer, intent(in) :: n
      real(pr), intent(in) :: tol
      real(pr), intent(in out) :: a(n, n)
      real(pr), intent(out) :: q(n)
      logical, intent(out) :: failed

      integer, parameter :: kt_max = 30
      real(pr) :: c, e(n), eps, f, g, h, s, temp, x, y, z
      integer :: i, j, k, kt, l, l2
      logical :: skip

      failed = .false.
      if (n == 1) then
         q(1) = a(1, 1)
         a(1, 1) = 1
         return
      end if

      ! Householder reduction to bidiagonal form
      eps = epsilon(eps)
      g = 0
      x = 0
      do i = 1, n
         e(i) = g
         l = i + 1
         s = sum(a(i:n, i)**2)
         g = 0
         if (tol <= s) then
            f = a(i, i)
            g = sqrt(s)
            if (f >= 0) g = -g
            h = f * g - s
            a(i, i) = f - g
            do j = l, n
               f = dot_product(a(i:n, i), a(i:n, j)) / h
               a(i:n, j) = a(i:n, j) + f * a(i:n, i)
            end do
         end if
         q(i) = g

         s = sum(a(i, l:n)**2)
         g = 0
         if (tol <= s) then
            if (i /= n) f = a(i, i + 1)
            g = sqrt(s)
            if (f >= 0) g = -g
            h = f * g - s
            if (i /= n) then
               a(i, i + 1) = f - g
               e(l:n) = a(i, l:n) / h
               do j = l, n
                  s = dot_product(a(j, l:n), a(i, l:n))
                  a(j, l:n) = a(j, l:n) + s * e(l:n)
               end do
            end if
         end if
         y = abs(q(i)) + abs(e(i))
         x = max(x, y)
      end do

      ! Accumulation of right-hand transformations
      a(n, n) = 1
      g = e(n)
      l = n
      do i = n - 1, 1, -1
         if (g /= 0) then
            h = a(i, i + 1) * g
            a(l:n, i) = a(i, l:n) / h
            do j = l, n
               s = dot_product(a(i, l:n), a(l:n, j))
               a(l:n, j) = a(l:n, j) + s * a(l:n, i)
            end do
         end if
         a(i, l:n) = 0
         a(l:n, i) = 0
         a(i, i) = 1
         g = e(i)
         l = i
      end do

      ! Diagonalization of the bidiagonal form
      eps = eps * x
      do k = n, 1, -1
         kt = 0
         do
            kt = kt + 1
            if (kt_max < kt) then
               failed = .true.
               return
            end if

            ! Test for splitting
            skip = .false.
            do l2 = k, 1, -1
               l = l2
               if (abs(e(l)) <= eps) then
                  skip = .true.
                  exit
               end if
               if (l /= 1) then
                  if (abs(q(l - 1)) <= eps) exit
               end if
            end do

            ! Cancellation of e(l) if l > 1
            if (.not. skip) then
               c = 0
               s = 1
               do i = l, k
                  f = s * e(i)
                  e(i) = c * e(i)
                  if (abs(f) <= eps) exit
                  g = q(i)
                  h = hypot(f, g)
                  q(i) = h
                  if (h == 0) then
                     g = 1
                     h = 1
                  end if
                  c = g / h
                  s = -f / h
               end do
            end if

            ! Test for convergence
            z = q(k)
            if (l == k) then
               if (z < 0) then
                  q(k) = -z
                  a(:, k) = -a(:, k)
               end if
               exit
            end if

            ! Shift from the bottom 2x2 minor
            x = q(l)
            y = q(k - 1)
            g = e(k - 1)
            h = e(k)
            f = ((y - z) * (y + z) + (g - h) * (g + h)) / (2 * h * y)
            g = hypot(f, 1._pr)
            if (f < 0) then
               temp = f - g
            else
               temp = f + g
            end if
            f = ((x - z) * (x + z) + h * (y / temp - h)) / x

            ! Next QR transformation
            c = 1
            s = 1
            do i = l + 1, k
               g = e(i)
               y = q(i)
               h = s * g
               g = g * c
               z = hypot(f, h)
               e(i - 1) = z
               if (z == 0) then
                  f = 1
                  z = 1
               end if
               c = f / z
               s = h / z
               f = x * c + g * s
               g = -x * s + g * c
               h = y * s
               y = y * c
               do j = 1, n
                  x = a(j, i - 1)
                  z = a(j, i)
                  a(j, i - 1) = x * c + z * s
                  a(j, i) = -x * s + z * c
               end do
               z = hypot(f, h)
               q(i - 1) = z
               if (z == 0) then
                  f = 1
                  z = 1
               end if
               c = f / z
               s = h / z
               f = c * g + s * y
               x = -s * g + c * y
            end do
            e(l) = 0
            e(k) = f
            q(k) = x
         end do
      end do
   end subroutine minfit

   subroutine svsort(d, v)
      !! Sort `d` in decreasing order, permuting the columns of `v` alike.
      real(pr), intent(in out) :: d(:)
      real(pr), intent(in out) :: v(:, :)
      real(pr) :: t, col(size(v, 1))
      integer :: j, j3
      do j = 1, size(d) - 1
         j3 = j - 1 + maxloc(d(j:), 1)
         t = d(j)
         d(j) = d(j3)
         d(j3) = t
         col = v(:, j)
         v(:, j) = v(:, j3)
         v(:, j3) = col
      end do
   end subroutine svsort
end module ForTimize__derivative_free_praxis
