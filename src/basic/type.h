#pragma once

#include <iostream>

#include "array.h"
#include "calculus.h"
#include "execTime.h"
#include "option.h"
#include "runtime.h"

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace Complex {
constexpr dComplex ci = dComplex(0.0, 1.0);  // Complex i
}

#if (VORTEX_IN_BEC1 || VORTEX_IN_BEC2 || REAL_TIME_PROPAGATION || DISSIPATIVE_SYSTEM || \
     ROTATING_BEC)
#define ComplexWaveFunction true
using WF_Array1D_t = Array<1, dComplex>;
using WF_Array2D_t = Array<2, dComplex>;
using WF_Array3D_t = Array<3, dComplex>;
using WF_double_t  = dComplex;
#else
using WF_Array1D_t = Array<1, double>;
using WF_Array2D_t = Array<2, double>;
using WF_Array3D_t = Array<3, double>;
using WF_double_t  = double;
#endif

#if (REAL_TIME_PROPAGATION || DISSIPATIVE_SYSTEM || ROTATING_BEC)
using GP_Array1D_t = Array<1, dComplex>;
using GP_Array2D_t = Array<2, dComplex>;
using GP_Array3D_t = Array<3, dComplex>;
using GP_double_t  = dComplex;
#else
using GP_Array1D_t = Array<1, double>;
using GP_Array2D_t = Array<2, double>;
using GP_Array3D_t = Array<3, double>;
using GP_double_t  = double;
#endif
