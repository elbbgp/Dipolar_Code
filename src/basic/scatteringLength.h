#pragma once

#include "type.h"

namespace ScatteringLength {
extern double a11, a12, a21, a22, af;  // scattering lengths
extern double g11, g12, g21, g22;

void readInputs();
void initialize();
constexpr auto* update = initialize;
}  // namespace ScatteringLength
