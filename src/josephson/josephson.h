/***************************************************************************************************

                                         Josephson coupling
                                         Author: Subrata Das
                                             Reference:
 [1]. W. Bao and Y. Cai, Mathematical Theory and Numerical Methods for Bose-Einstein Condensation,
ArXiv Preprint ArXiv:1212.5341 (2012).
 [2]. My calculation

  CASE 1: Coupling factor is real
  i dPsi_1/dt = ( H0+Veff + delta1 )Psi_1 - lambda*Psi_2 , lambda is real
  i dPsi_2/dt = ( H0+Veff + delta2 )Psi_2 - lambda*Psi_1

  CASE 2: Coupling factor is real
  i dPsi_1/dt = ( H0+Veff + delta1)Psi_1 - lambda*exp(i phi)*Psi_2 , lambda is real
  i dPsi_2/dt = ( H0+Veff + delta1)Psi_2 - lambda**exp(-i phi)*Psi_1


****************************************************************************************************/
#pragma once

#include "basic.h"
#include "condensate.h"
#if JOSEPHSON_JUNCTION

#if NO_OF_COMPONENT == 1
#warning "Turning off Josephson junction. (Single component)"
#undef JOSEPHSON_JUNCTION
#endif

#define COUPLING_FACTORE_COMPLEX false

namespace Josephson {
extern double lambda;
extern double phase;
extern double delta1, delta2;
void readInputs();
void initialize();
void josephsonCoupling(Condensate &BEC1, Condensate &BEC2, double time);
}  // namespace Josephson

#endif