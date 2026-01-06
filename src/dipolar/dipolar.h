#pragma once

#include "basic.h"
#include "component.h"
#include "helper.h"

#if DIPOLAR_BEC
#include "fft.h"

#if (DIPOLAR_BEC < 0 || DIPOLAR_BEC > 3)
#warning "value of DIPOLAR_BEC must be 0, 1, 2 or 3 :: set to false"
#undef DIPOLAR_BEC
#define DIPOLAR_BEC 0
#endif

#define DIPOLAR_CORRECTION true
#define LHY_CORRECTION_DIPOLAR true
namespace Dipolar {
extern Array<3, double> VDD;
extern double tuneAng;

#if DIPOLAR_BEC == 3
extern double dipMoment1, dipMoment2;
extern double gDD11, gDD12, gDD21, gDD22;
#elif DIPOLAR_BEC == 1
extern double dipMoment1;
extern double gDD11;
#elif DIPOLAR_BEC == 2
extern double dipMoment2;
extern double gDD22;
#endif
#if DIPOLAR_CORRECTION
extern double Rcutoff;
#endif

#if LHY_CORRECTION_DIPOLAR
namespace LHY {
extern double gamma11, gamma22;
}  // namespace LHY
#endif

void readInputs();
void initialize();
void writeOutputs();

constexpr auto* update = initialize;

void calcDipolarPotential(Array<3, double>& VDD);
void calcFFTwaveFunction(const WF_Array3D_t& Psi, Array<3, double>& PsiDD2);
}  // namespace Dipolar

#endif
