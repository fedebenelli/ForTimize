module ForTimize__random
   !! Seedable random number stream for the stochastic optimizers.
   !!
   !! Each optimizer run owns its stream, so results are reproducible for a
   !! given seed, runs do not interfere with each other, and the intrinsic
   !! `random_number` state of the user's program is left untouched.
   !!
   !! The generator is L'Ecuyer's MRG32k3a, computed in double precision
   !! (exact, no integer overflow).
   !!
   !! Reference: P. L'Ecuyer, Good parameters and implementations for
   !! combined multiple recursive random number generators, Operations
   !! Research 47 (1999) 159-164.
   use ForTimize__constants, only: pr
   use iso_fortran_env, only: real64, int64
   implicit none
   private

   public :: RandomStream

   integer, parameter :: dp = real64
   real(dp), parameter :: m1 = 4294967087._dp, m2 = 4294944443._dp
   real(dp), parameter :: a12 = 1403580._dp, a13n = 810728._dp
   real(dp), parameter :: a21 = 527612._dp, a23n = 1370589._dp
   real(dp), parameter :: norm = 1._dp / (m1 + 1)

   type :: RandomStream
      real(dp) :: s1(3) = 12345._dp
      real(dp) :: s2(3) = 12345._dp
   contains
      procedure :: seed => rs_seed
      procedure :: uniform => rs_uniform
      procedure :: uniform_in => rs_uniform_in
      procedure :: integer => rs_integer
      procedure :: normal => rs_normal
      procedure :: permutation => rs_permutation
   end type RandomStream

contains

   subroutine rs_seed(self, seed)
      !! Initialize the stream from an integer seed.
      class(RandomStream), intent(in out) :: self
      integer, intent(in) :: seed
      integer(int64), parameter :: m = 2147483647_int64
      integer(int64) :: s
      real(pr) :: r
      integer :: i

      ! Park-Miller steps (no overflow in 64 bits) spread the seed over the
      ! six state words, all of which must lie in [1, m1) or [1, m2)
      s = modulo(int(seed, int64), m - 1) + 1
      do i = 1, 3
         s = modulo(48271_int64 * s, m)
         self%s1(i) = real(s, dp)
         s = modulo(48271_int64 * s, m)
         self%s2(i) = real(s, dp)
      end do
      do i = 1, 20
         r = self%uniform()
      end do
   end subroutine rs_seed

   function rs_uniform(self) result(u)
      !! Uniform deviate in (0, 1).
      class(RandomStream), intent(in out) :: self
      real(pr) :: u
      real(dp) :: p1, p2

      p1 = a12 * self%s1(2) - a13n * self%s1(1)
      p1 = p1 - aint(p1 / m1) * m1
      if (p1 < 0) p1 = p1 + m1
      self%s1 = [self%s1(2), self%s1(3), p1]

      p2 = a21 * self%s2(3) - a23n * self%s2(1)
      p2 = p2 - aint(p2 / m2) * m2
      if (p2 < 0) p2 = p2 + m2
      self%s2 = [self%s2(2), self%s2(3), p2]

      if (p1 > p2) then
         u = real((p1 - p2) * norm, pr)
      else
         u = real((p1 - p2 + m1) * norm, pr)
      end if
   end function rs_uniform

   function rs_uniform_in(self, lb, ub) result(x)
      !! Uniform point in the box `[lb, ub]`.
      class(RandomStream), intent(in out) :: self
      real(pr), intent(in) :: lb(:), ub(:)
      real(pr) :: x(size(lb))
      integer :: i
      do i = 1, size(lb)
         x(i) = lb(i) + self%uniform() * (ub(i) - lb(i))
      end do
   end function rs_uniform_in

   integer function rs_integer(self, lo, hi) result(k)
      !! Uniform integer in `[lo, hi]`.
      class(RandomStream), intent(in out) :: self
      integer, intent(in) :: lo, hi
      k = lo + min(int(self%uniform() * (hi - lo + 1)), hi - lo)
   end function rs_integer

   function rs_normal(self) result(z)
      !! Standard normal deviate (Box-Muller).
      class(RandomStream), intent(in out) :: self
      real(pr) :: z
      real(pr), parameter :: twopi = 2 * acos(-1._pr)
      real(pr) :: u1, u2
      u1 = self%uniform()
      u2 = self%uniform()
      z = sqrt(-2 * log(u1)) * cos(twopi * u2)
   end function rs_normal

   function rs_permutation(self, n) result(p)
      !! Random permutation of `1, ..., n` (Fisher-Yates).
      class(RandomStream), intent(in out) :: self
      integer, intent(in) :: n
      integer :: p(n)
      integer :: i, j, tmp
      p = [(i, i = 1, n)]
      do i = n, 2, -1
         j = self%integer(1, i)
         tmp = p(i)
         p(i) = p(j)
         p(j) = tmp
      end do
   end function rs_permutation
end module ForTimize__random
