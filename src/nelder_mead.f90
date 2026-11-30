module ForTimize__unconstrained_nelder_mead
   !! Nelder-Mead simplex method.
   !!
   !! Based on Algorithm AS 47 (R. O'Neill, 1971, Applied Statistics 20,
   !! 338-345) with the corrections by Chambers and Ertel (1974), Benyon
   !! (1976) and Hill (1978), as implemented in Fortran 90 by John Burkardt
   !! (`asa047`, GNU LGPL,
   !! https://people.math.sc.edu/Burkardt/f_src/asa047/asa047.html).
   !! Adapted to ForTimize: it evaluates the problem through an `Evaluator`
   !! (no global state) and honours the iteration and evaluation limits and
   !! the user monitor.
   !!
   !! Reference: J. Nelder, R. Mead, A simplex method for function
   !! minimization, Computer Journal 7 (1965) 308-313.
   use ForTimize__constants, only: pr
   use ForTimize__status, only: STATUS_CONVERGED, STATUS_MAX_ITER, &
      STATUS_MAX_FEVALS, STATUS_STOPPED_BY_USER, STATUS_INVALID_INPUT
   use ForTimize__evaluator, only: Evaluator
   use ForTimize__result, only: OptimizeResult
   use ForTimize__optimizer, only: Optimizer, Capabilities
   implicit none
   private

   public :: NelderMead

   type, extends(Optimizer) :: NelderMead
      !! Nelder-Mead simplex method. Derivative free, unconstrained.
      !!
      !! Converges when the root mean square deviation of the objective
      !! values at the simplex vertices is at most `ftol` and the best vertex
      !! passes a local optimality test. If the test fails the method
      !! restarts from the best point.
      real(pr), allocatable :: step(:)
         !! Size of the initial simplex along each variable. The default is
         !! `0.1 * max(1, |x0|)`. It should reflect the scale of the variables.
      integer :: konvge = 10
         !! The convergence test is done every `konvge` iterations
   contains
      procedure :: solve => nm_solve
      procedure :: capabilities => nm_capabilities
      procedure :: name => nm_name
   end type NelderMead

contains

   function nm_name(self) result(name)
      class(NelderMead), intent(in) :: self
      character(len=:), allocatable :: name
      name = "NelderMead"
   end function nm_name

   function nm_capabilities(self) result(caps)
      class(NelderMead), intent(in) :: self
      type(Capabilities) :: caps
      caps = Capabilities()
   end function nm_capabilities

   recursive subroutine nm_solve(self, ev, x, res)
      class(NelderMead), intent(in out) :: self
      type(Evaluator), intent(in out) :: ev
      real(pr), intent(in out) :: x(:)
      type(OptimizeResult), intent(in out) :: res

      real(pr), parameter :: rcoeff = 1, ecoeff = 2, ccoeff = 0.5_pr
      real(pr), parameter :: eps = 1e-3_pr

      integer :: n, i, j, l, ihi, ilo, jcount, iter
      real(pr) :: p(size(x), size(x) + 1), y(size(x) + 1)
      real(pr) :: pbar(size(x)), pstar(size(x)), p2star(size(x))
      real(pr) :: start(size(x)), xmin(size(x)), step(size(x))
      real(pr) :: ystar, y2star, ylo, ynewlo, del, rq, xj, z, mean
      logical :: optimal

      n = size(x)

      if (allocated(self%step)) then
         if (size(self%step) /= n) then
            res%status = STATUS_INVALID_INPUT
            res%message = "NelderMead: size(step) differs from size(x)"
            return
         end if
         step = self%step
      else
         step = 0.1_pr * max(1._pr, abs(x))
      end if

      if (self%konvge < 1 .or. self%ftol <= 0) then
         res%status = STATUS_INVALID_INPUT
         res%message = "NelderMead: konvge and ftol must be positive"
         return
      end if

      rq = self%ftol**2 * n
      start = x
      del = 1
      iter = 0

      restarts: do
         ! Initial simplex around `start`
         p(:, n + 1) = start
         y(n + 1) = ev%f(start)
         do j = 1, n
            xj = start(j)
            start(j) = start(j) + step(j) * del
            p(:, j) = start
            y(j) = ev%f(start)
            start(j) = xj
         end do

         ilo = minloc(y, 1)
         ylo = y(ilo)
         jcount = self%konvge

         iterations: do
            if (ev%exhausted()) then
               res%status = STATUS_MAX_FEVALS
               exit restarts
            end if
            if (iter >= self%max_iter) then
               res%status = STATUS_MAX_ITER
               exit restarts
            end if
            iter = iter + 1
            if (ev%report(iter, p(:, ilo), y(ilo))) then
               res%status = STATUS_STOPPED_BY_USER
               exit restarts
            end if

            ihi = maxloc(y, 1)
            ynewlo = y(ihi)

            ! Centroid of the vertices except the highest one
            do i = 1, n
               pbar(i) = (sum(p(i, :)) - p(i, ihi)) / n
            end do

            ! Reflection through the centroid
            pstar = pbar + rcoeff * (pbar - p(:, ihi))
            ystar = ev%f(pstar)

            if (ystar < ylo) then
               ! Successful reflection, try an extension
               p2star = pbar + ecoeff * (pstar - pbar)
               y2star = ev%f(p2star)
               if (ystar < y2star) then
                  p(:, ihi) = pstar
                  y(ihi) = ystar
               else
                  p(:, ihi) = p2star
                  y(ihi) = y2star
               end if
            else
               l = count(ystar < y)
               if (1 < l) then
                  p(:, ihi) = pstar
                  y(ihi) = ystar
               else if (l == 0) then
                  ! Contraction on the y(ihi) side of the centroid
                  p2star = pbar + ccoeff * (p(:, ihi) - pbar)
                  y2star = ev%f(p2star)
                  if (y(ihi) < y2star) then
                     ! Shrink the whole simplex towards the best vertex
                     do j = 1, n + 1
                        p(:, j) = (p(:, j) + p(:, ilo)) * 0.5_pr
                        y(j) = ev%f(p(:, j))
                     end do
                     ilo = minloc(y, 1)
                     ylo = y(ilo)
                     cycle iterations
                  else
                     p(:, ihi) = p2star
                     y(ihi) = y2star
                  end if
               else
                  ! l == 1: contraction on the reflection side
                  p2star = pbar + ccoeff * (pstar - pbar)
                  y2star = ev%f(p2star)
                  if (y2star <= ystar) then
                     p(:, ihi) = p2star
                     y(ihi) = y2star
                  else
                     p(:, ihi) = pstar
                     y(ihi) = ystar
                  end if
               end if
            end if

            if (y(ihi) < ylo) then
               ylo = y(ihi)
               ilo = ihi
            end if

            jcount = jcount - 1
            if (0 < jcount) cycle iterations

            ! Convergence test on the spread of the simplex values
            jcount = self%konvge
            mean = sum(y) / (n + 1)
            z = sum((y - mean)**2)
            if (z <= rq) exit iterations
         end do iterations

         ! Check that the best vertex is a local minimum by probing
         ! around it along each variable
         xmin = p(:, ilo)
         ynewlo = y(ilo)
         optimal = .true.
         do i = 1, n
            del = step(i) * eps
            xmin(i) = xmin(i) + del
            z = ev%f(xmin)
            if (z < ynewlo) then
               optimal = .false.
               exit
            end if
            xmin(i) = xmin(i) - del - del
            z = ev%f(xmin)
            if (z < ynewlo) then
               optimal = .false.
               exit
            end if
            xmin(i) = xmin(i) + del
         end do

         if (optimal) then
            res%status = STATUS_CONVERGED
            exit restarts
         end if

         ! Restart from the improved point with a small simplex
         start = xmin
         del = eps
      end do restarts

      ilo = minloc(y, 1)
      x = p(:, ilo)
      res%f = y(ilo)
      res%n_iter = iter
   end subroutine nm_solve
end module ForTimize__unconstrained_nelder_mead
