#pragma once

#include "type.h"

namespace GP {
extern size_t nGround;
extern const double dt;
extern double timeInitial, timeFinal, fileSavingTimeGap;
extern size_t getIndex1D, getIndex2D, getIndex3D;


#if DISSIPATIVE_SYSTEM
namespace Damping {
extern double gamma;
}  // namespace Damping
#endif

void readInputs();
}  // namespace GP
