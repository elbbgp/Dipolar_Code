#pragma once
#include "type.h"

namespace Space {
extern const double dx, dy, dz;
extern const size_t NX, NY, NZ;
extern const double minX, maxX, minY, maxY, minZ, maxZ;
extern const bool isEndPoint;
extern const Array<1, double> X;
extern const Array<1, double> Y;
extern const Array<1, double> Z;

extern const Array<1, double> X2;
extern const Array<1, double> Y2;
extern const Array<1, double> Z2;

extern Array<3, double> R2;

void initialize();
}  // namespace Space
