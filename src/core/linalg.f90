module ForTimize__linalg
   !! Small dense linear algebra helpers (no LAPACK dependency).
   use ForTimize__constants, only: pr
   implicit none
   private

   public :: symmetric_eigen

contains

   pure subroutine symmetric_eigen(a, w, v)
      !! Eigenvalues `w` and orthonormal eigenvectors `v` (columns) of the
      !! symmetric matrix `a`, by the cyclic Jacobi method. Accurate also for
      !! small eigenvalues, which matters for covariance matrices.
      real(pr), intent(in) :: a(:, :)
      real(pr), intent(out) :: w(:)
      real(pr), intent(out) :: v(:, :)

      integer, parameter :: max_sweeps = 100
      real(pr) :: b(size(a, 1), size(a, 1)), off, scale, theta, t, c, s, tau
      real(pr) :: bpp, bqq, bpq, vp(size(a, 1)), vq(size(a, 1)), bp(size(a, 1))
      integer :: n, p, q, i, sweep

      n = size(a, 1)
      b = 0.5_pr * (a + transpose(a))
      v = 0
      do i = 1, n
         v(i, i) = 1
      end do

      scale = sqrt(sum(b**2))
      do sweep = 1, max_sweeps
         off = 0
         do q = 2, n
            off = off + sum(b(:q - 1, q)**2)
         end do
         if (sqrt(off) <= epsilon(1._pr) * scale .or. off == 0) exit

         do p = 1, n - 1
            do q = p + 1, n
               bpq = b(p, q)
               if (bpq == 0) cycle
               bpp = b(p, p)
               bqq = b(q, q)
               theta = (bqq - bpp) / (2 * bpq)
               t = sign(1._pr, theta) / (abs(theta) + sqrt(theta**2 + 1))
               c = 1 / sqrt(t**2 + 1)
               s = t * c
               tau = s / (1 + c)

               ! Rotate rows and columns p and q
               bp = b(:, p)
               b(:, p) = bp - s * (b(:, q) + tau * bp)
               b(:, q) = b(:, q) + s * (bp - tau * b(:, q))
               b(p, :) = b(:, p)
               b(q, :) = b(:, q)
               b(p, p) = bpp - t * bpq
               b(q, q) = bqq + t * bpq
               b(p, q) = 0
               b(q, p) = 0

               vp = v(:, p)
               vq = v(:, q)
               v(:, p) = c * vp - s * vq
               v(:, q) = s * vp + c * vq
            end do
         end do
      end do

      do i = 1, n
         w(i) = b(i, i)
      end do
   end subroutine symmetric_eigen
end module ForTimize__linalg
