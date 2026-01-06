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
#include "magneticField.h"

namespace MagneticField {
double fieldGradient;
double dipoleMoment;
Array<3, double> potential;

}  // namespace MagneticField

void MagneticField::readInputs() { readVal(fieldGradient, "MagneticField::fieldGradient"); }
void MagneticField::initialize() {
    using namespace Space;
    using namespace GlobalConst;
    potential.resize(NX, NY, NZ);
    double factor = -(BohrMagneton * Trap::lengthScale / hbar) *
                    (dipoleMoment * fieldGradient / (2 * PI * Trap::frequency)) *
                    0.01;  // 1 Gauss/cm = 0.01 SI
    for (size_t i = 0; i < NX; i++) {
        for (size_t j = 0; j < NY; j++) {
            for (size_t k = 0; k < NZ; k++) {
                potential(i, j, k) = factor * Z(k);
            }
        }
    }
}
