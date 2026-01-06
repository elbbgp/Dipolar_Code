#pragma once
#include "basic.h"
#include "component.h"
#include "crank-nicolson.h"
#include "energy.h"
#include "globalconstant.h"
#include "helper.h"
#include "potential.h"
#include "readFile.h"
#include "wavefunction.h"
#include "writeData.h"

#if DIPOLAR_BEC
#include "dipolar.h"
#endif

#if JOSEPHSON_JUNCTION
#include "josephson.h"
#endif

#if PADDLE_POTENTIAL
#include "paddle.h"
#endif

#if VORTEX_IN_BEC1 || VORTEX_IN_BEC2
#include "vortex.h"
#endif

#if ROTATING_BEC
#include "rotation.h"
#endif

#if MAGNETIC_FIELD_GRADIENT
#include "magneticField.h"
#endif

void initialize();

#if GENERATE_GROUND_STATE
void generateGroundState();
#endif
