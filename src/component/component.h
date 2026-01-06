#pragma once
#include "basic.h"
#include "condensate.h"

namespace Component {
#if NO_OF_COMPONENT == 1
extern Condensate BEC1;
#elif NO_OF_COMPONENT == 2
extern Condensate BEC1, BEC2;
#endif

void readInputs();
}  // namespace Component
