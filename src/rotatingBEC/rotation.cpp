#include "rotation.h"

#include "basic.h"

namespace Rotating_BEC {
double Omega;
}

void Rotating_BEC::initialize() { readVal(Omega, "Rotating_BEC::Omega"); }
