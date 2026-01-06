#pragma once
#include "type.h"

namespace Trap {
extern Array<3, double> V1, V2;
extern double frequency;
extern double massRatio;
extern double lambda_x, lambda_y, lambda_z;  // omega_x/omega0, omega_y/omega0, omega_z/omega0
extern double Height;
extern double Ramp;
extern double In_pos;
extern double Width;
extern double  V_D, WD, DD;
#if FREQUENCY_INPUT_BY_VALUE
extern double omega_x, omega_y, omega_z;
#endif
extern double lengthScale;
extern double timeTrapFrame;  //  dt in milliseconds
extern double mass0;          // mass used to calculate Characteristic length

void readInputs();
void initialize();
}  // namespace Trap
