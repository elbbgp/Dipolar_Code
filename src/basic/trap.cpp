#include "trap.h"

#include "component.h"
#include "globalconstant.h"

namespace Trap {
using Space::NX;
using Space::NY;
using Space::NZ;

Array<3, double> V1(NX, NY, NZ), V2(NX, NY, NZ);
double frequency;                     // omega0
double lambda_x, lambda_y, lambda_z;  // omega_x/omega0, omega_y/omega0, omega_z/omega0
double V_D, WD, DD;
double Height, Ramp, In_pos, Width;
#if FREQUENCY_INPUT_BY_VALUE
double omega_x, omega_y, omega_z;
#endif
double lengthScale;    // Characteristic length
double timeTrapFrame;  //  time in milliseconds
double massRatio;      // mass ratio
double mass0;          // mass used to calculate Characteristic length
}  // namespace Trap

void Trap::readInputs() {
#if FREQUENCY_INPUT_BY_VALUE
    readVal(omega_x, "omega_x");
    readVal(omega_y, "omega_y");
    readVal(omega_z, "omega_z");

    frequency = pow(omega_x * omega_y * omega_z, 1.0 / 3);
    lambda_x  = omega_x / frequency;
    lambda_y  = omega_y / frequency;
    lambda_z  = omega_z / frequency;
#else
    readVal(lambda_x, "lambda_x");
    readVal(lambda_y, "lambda_y");
    readVal(lambda_z, "lambda_z");
    readVal(frequency, "frequency");
    readVal(V_D, "V_D");
    readVal(WD, "WD");
    readVal(DD, "DD");
    readVal(Height, "Height");
    readVal(Ramp, "Ramp");
    readVal(In_pos, "In_pos");
    readVal(Width, "Width");
#endif
}

void Trap::initialize() {
    using namespace GlobalConst;
    using namespace Component;

#if NO_OF_COMPONENT == 1
    mass0 = BEC1.atom.mass;
#elif NO_OF_COMPONENT == 2
    massRatio = BEC1.atom.mass / BEC2.atom.mass;
    mass0     = BEC1.atom.mass;
#endif
    timeTrapFrame = 1000 / (2 * PI * frequency);
    lengthScale   = sqrt(hbar / (mass0 * AMU * 2 * PI * frequency));
}
