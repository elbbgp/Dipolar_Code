/***************************************************************************************************

                          Potential due to uniform magnetic field gradient
                                        Author: Subrata Das
                                           Term: -mu*B'*z
                                  where mu=magnetic dipole moment
                                 B'=magnetic field gradient along z
                                       z=position aong z-axis


 Ref: H. Saito, Y. Kawaguchi, and M. Ueda, Ferrofluidity in a Two-Component Dipolar Bose-Einstein
Condensate, Phys. Rev. Lett. 102, 230403 (2009)

****************************************************************************************************/

#pragma once
#include "basic.h"

namespace MagneticField {
extern double fieldGradient;
extern double dipoleMoment;
extern Array<3, double> potential;
void readInputs();
void initialize();
}  // namespace MagneticField