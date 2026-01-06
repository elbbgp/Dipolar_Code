#include "space.h"

namespace Space {
#if DIPOLAR_BEC
#define GRID_BY_NUMBER_OF_POINTS true
#else
#define GRID_BY_NUMBER_OF_POINTS true
#endif

#if GRID_BY_NUMBER_OF_POINTS
extern const double dx = 0.08, dy = 0.08, dz = 0.2;
extern const size_t NX = 512, NY = 512, NZ = 128;  // 1 << x means 2^x
extern const double minX = -(dx * NX / 2), maxX = (dx * NX / 2);
extern const double minY = -(dy * NY / 2), maxY = (dy * NY / 2);
extern const double minZ = -(dz * NZ / 2), maxZ = (dz * NZ / 2);
extern const bool isEndPoint = false;

extern const Array<1, double> X = linspaceStep(minX, maxX, dx, isEndPoint);
extern const Array<1, double> Y = linspaceStep(minY, maxY, dy, isEndPoint);
extern const Array<1, double> Z = linspaceStep(minZ, maxZ, dz, isEndPoint);

#else
extern const double dx = 0.5, dy = 0.5, dz = 0.5;
constexpr double lim     = 20;
extern const double minX = -lim, maxX = lim, minY = -lim, maxY = lim, minZ = -lim, maxZ = lim;
extern const bool isEndPoint = true;

extern const Array<1, double> X = linspaceStep(minX, maxX, dx, isEndPoint);
extern const Array<1, double> Y = linspaceStep(minY, maxY, dy, isEndPoint);
extern const Array<1, double> Z = linspaceStep(minZ, maxZ, dz, isEndPoint);
extern const size_t NX          = X.totalSize();
extern const size_t NY          = Y.totalSize();
extern const size_t NZ          = Z.totalSize();
#endif

extern const Array<1, double> X2 = power(X, 2);
extern const Array<1, double> Y2 = power(Y, 2);
extern const Array<1, double> Z2 = power(Z, 2);

Array<3, double> R2;

}  // namespace Space

void Space::initialize() {
    R2.resize(NX, NY, NZ);
    for (size_t i = 0; i < NX; i++) {
        for (size_t j = 0; j < NY; j++) {
            for (size_t k = 0; k < NZ; k++) {
                R2(i, j, k) = X2(i) + Y2(j) + Z2(k);
            }
        }
    }
}
