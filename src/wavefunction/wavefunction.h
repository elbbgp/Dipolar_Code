#pragma once
#include "basic.h"

namespace Wavefunction {
namespace Gaussian {
extern Array<3, double> WF;
extern double x0, y0, z0;  // center of the WF
void calcWF();
}  // namespace Gaussian

// Gaussian wavefunction with random phase
namespace Gaussian_2 {
extern Array<3, dComplex> WF;
extern double x0, y0, z0;  // center of the WF
void calcWF();
}  // namespace Gaussian_2

}  // namespace Wavefunction
