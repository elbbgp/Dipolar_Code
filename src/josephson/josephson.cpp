/***************************************************************************************************

                                         Josephson coupling
                                         Author: Subrata Das
                                             Reference:
 [1]. W. Bao and Y. Cai, Mathematical Theory and Numerical Methods for Bose-Einstein Condensation,
ArXiv Preprint ArXiv:1212.5341 (2012).
 [2]. My calculation

  CASE 1: Coupling factor is real
  i dPsi_1/dt = (H0+Veff)Psi_1 - lambda*Psi_2 , lambda is real
  i dPsi_2/dt = (H0+Veff)Psi_2 - lambda*Psi_1

  CASE 2: Coupling factor is real
  i dPsi_1/dt = (H0+Veff)Psi_1 - lambda*exp(i phi)*Psi_2 , lambda is real
  i dPsi_2/dt = (H0+Veff)Psi_2 - lambda**exp(-i phi)*Psi_1

****************************************************************************************************/

#include "josephson.h"

#if JOSEPHSON_JUNCTION
using namespace Space;
using Complex::ci;

namespace Josephson {
double Rabi, lambda;
double phase  = 0;
double delta1 = 0, delta2 = 0;
}  // namespace Josephson

void Josephson::readInputs() { readVal(Rabi, "Josephson::Rabi"); }
void Josephson::initialize() { Josephson::lambda = Josephson::Rabi / (2 * M_PI * Trap::frequency); }

void Josephson::josephsonCoupling(Condensate &BEC1, Condensate &BEC2, double time) {
    static WF_Array3D_t WF1(NX, NY, NZ), WF2(NX, NY, NZ);
    WF1 = BEC1.Wavefunction, WF2 = BEC2.Wavefunction;
    double cs = cos(Josephson::lambda * time);

#if COUPLING_FACTORE_COMPLEX == false
    dComplex sn1 = dComplex(0, sin(Josephson::lambda * time));
    dComplex sn2 = sn1;
#else
    dComplex sn1 = exp(ci * phase) * ci * sin(Josephson::lambda * time);
    dComplex sn2 = exp(-ci * phase) * ci * sin(Josephson::lambda * time);
#endif

    for (size_t i = 0; i < NX; i++) {
        for (size_t j = 0; j < NY; j++) {
            for (size_t k = 0; k < NZ; k++) {
                WF_double_t wf1 = WF1(i, j, k), wf2 = WF2(i, j, k);
                BEC1.Wavefunction(i, j, k) = cs * wf1 + sn1 * wf2;
                BEC2.Wavefunction(i, j, k) = cs * wf2 + sn2 * wf1;
            }
        }
    }
}

#endif
