module ForTimize__finite_diff
   !! Step selection for finite-difference derivatives.
   !!
   !! Derivatives are approximated as
   !! \( (f(x + h_+) - f(x - h_-)) / (h_+ + h_-) \),
   !! which is a central difference when \(h_+ = h_- \) and a one-sided
   !! difference when one of the steps is zero (next to a bound).
   use ForTimize__constants, only: pr
   implicit none
   private

   real(pr), public, parameter :: fd_rel_step = epsilon(1._pr)**(1._pr/3._pr)
      !! Relative step, optimal for central differences.
   real(pr), public, parameter :: fd_rel_step_one_sided = sqrt(epsilon(1._pr))
      !! Relative step, optimal for one-sided differences.

   public :: fd_steps

contains

   pure subroutine fd_steps(xi, hp, hm, lb, ub)
      !! Forward (`hp`) and backward (`hm`) steps for the variable `xi`.
      !! If bounds are given the steps never leave `[lb, ub]`.
      real(pr), intent(in) :: xi
      real(pr), intent(out) :: hp !! Step forward
      real(pr), intent(out) :: hm !! Step backward
      real(pr), optional, intent(in) :: lb !! Lower bound of the variable
      real(pr), optional, intent(in) :: ub !! Upper bound of the variable

      real(pr) :: h

      h = fd_rel_step * max(1._pr, abs(xi))
      hp = h
      hm = h

      if (present(lb)) then
         if (xi - h < lb) hm = 0
      end if
      if (present(ub)) then
         if (xi + h > ub) hp = 0
      end if

      if (hp == 0 .and. hm == 0) then
         ! Interval narrower than the step, use all of it
         if (present(ub)) hp = max(ub - xi, 0._pr)
         if (present(lb)) hm = max(xi - lb, 0._pr)
      else if (hp == 0 .or. hm == 0) then
         ! One-sided difference next to a bound: smaller optimal step
         h = fd_rel_step_one_sided * max(1._pr, abs(xi))
         if (hp > 0) hp = h
         if (hm > 0) hm = h
      end if
   end subroutine fd_steps
end module ForTimize__finite_diff
