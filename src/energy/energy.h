#pragma once
#include "basic.h"
#include "condensate.h"
#include "crank-nicolson.h"
#if DIPOLAR_BEC
#include "dipolar.h"
#endif

#if NO_OF_COMPONENT == 1
void calcMuEnergy(Condensate &BEC1, double &mu1, double &en, double &enk, double &env, double &enc, double &end, double &enlhy);
#elif NO_OF_COMPONENT == 2
void calcMuEnergy(Condensate &BEC1, Condensate &BEC2, double &mu1, double &mu2, double &en);
#endif

#if !GENERATE_GROUND_STATE
void calcFluidEnergy(Condensate &BEC, double &comEne, double &inComEne, double &sfEne);
#endif
