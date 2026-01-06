#pragma once

#include "basic.h"
#include "component.h"
#if DIPOLAR_BEC
#include "dipolar.h"
#endif

#if ROTATING_BEC
#include "rotation.h"
#endif

template <class T>
class Coefficient {
   public:
    T x, y, z;
};

template <class T>
class CNCoefficient {
   public:
    Coefficient<T> A, B, C;
    Coefficient<Array<1, T>> Alpha, Gamma;
};

template <class T>
class CNCoefficientRotating {
   public:
    Coefficient<T> A, B, C;
    Coefficient<Array<1, dComplex>> Ap, Am;
    Coefficient<Array<2, dComplex>> Alpha, Gamma;
};

namespace CrankNicolson {
#if NO_OF_COMPONENT == 1
extern Array<3, double> Vcn1;
#if ROTATING_BEC
extern CNCoefficientRotating<GP_double_t> coFirstComp;
#else
extern CNCoefficient<GP_double_t> coFirstComp;
#endif
#elif NO_OF_COMPONENT == 2
extern Array<3, double> Vcn1, Vcn2;
#if ROTATING_BEC == 1
extern CNCoefficientRotating<GP_double_t> coFirstComp;
extern CNCoefficient<GP_double_t> coSecComp;
#elif ROTATING_BEC == 2
extern CNCoefficient<GP_double_t> coFirstComp;
extern CNCoefficientRotating<GP_double_t> coSecComp;
#elif ROTATING_BEC == 3
extern CNCoefficientRotating<GP_double_t> coFirstComp, coSecComp;
#else
extern CNCoefficient<GP_double_t> coFirstComp, coSecComp;
#endif
#endif

void nonDerivative();

void genCoefficient(Condensate &BEC, CNCoefficient<GP_double_t> &coef);
void spatialDerivative(Condensate &BEC, CNCoefficient<GP_double_t> &coef);

/*********************************************************************
                           for Rotating BEC
**********************************************************************/
void genCoefficient(Condensate &BEC, CNCoefficientRotating<GP_double_t> &coef, double control_par);
void spatialDerivative(Condensate &BEC, CNCoefficientRotating<GP_double_t> &coef );
}  // namespace CrankNicolson
