module ForTimize__derivative_free
   !! Derivative-free optimizers: Powell's methods from PRIMA and Brent's PRAXIS.
   use ForTimize__derivative_free_praxis, only: Praxis
   use ForTimize__derivative_free_prima, only: PrimaOptimizer, BOBYQA, NEWUOA, &
      UOBYQA, COBYLA
   implicit none
end module ForTimize__derivative_free
