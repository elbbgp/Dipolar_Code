/***************************************************************************************************

                                        File: potential.cpp
                           Details: Contains different type of potential.

                                       


****************************************************************************************************/

#include "potential.h"
#include "trap.h"
using namespace Space;
using namespace Trap;

//double V_D = Trap::V_D;
//double WD  = Trap::WD;
//double DD  = Trap::DD;


namespace Potential {
namespace harmonic {
Array<3, double> V;
double lambda_x = 1, lambda_y = 1, lambda_z = 5;  // omega_x/omega0, omega_y/omega0, omega_z/omega0
double x0 = 0, y0 = 0, z0 = 0;
}  // namespace harmonic

#if DOUBLE_WELL_POTENTIAL
namespace doubleWell {
Array<3, double> Vleft, Vright, V;
double V0 = 1;  // Amplitude of the potential
double a, b;    // see the top of the files
double kappa = 1, lambda = 1;
double xright = 0, yright = 0, zright = 0;  // Position of right well
double xleft = 0, yleft = 0, zleft = 0;     // Position of left well
}  // namespace doubleWell
#endif

#if OPTICAL_LATTICE_POTENTIAL
namespace opticalLattice {
Array<3, double> V;  // Optical lattice potential;
double a;            // lattice constsnt
double V0;           // Max amplitude of potential
}  // namespace opticalLattice
#endif
}  // namespace Potential

void Potential::harmonic::calcPotential(double put_time ) {
    V.resize(NX, NY, NZ);
//    V_D = 10;
//    WD = 0.5;
    for (size_t i = 0; i < NX; i++) {
        for (size_t j = 0; j < NY; j++) {
            for (size_t k = 0; k < NZ; k++) {
                V(i, j, k) =
                    0.5 * (pow((lambda_x * X(i) - x0), 2) + pow(lambda_y * (Y(j) - y0), 2) +
                           pow(lambda_z * (Z(k) - z0), 2)) + Trap::Height*exp( - pow( X(i)- (Trap::Ramp * put_time +Trap::In_pos),2) / (2 * Trap::Width * Trap::Width)  ) ;
            }
        }
    }
}




#if DOUBLE_WELL_POTENTIAL
void Potential::doubleWell::readInputs() {
    readVal(Potential::doubleWell::V0, "Potential::doubleWell::V0");
    readVal(Potential::doubleWell::xright, "Potential::doubleWell::xright");
    readVal(Potential::doubleWell::xleft, "Potential::doubleWell::xleft");
    readVal(Potential::doubleWell::kappa, "kappa");
    // Potential::doubleWell::kappa = Trap::kappa;
}
void Potential::doubleWell::calcPotential() {
    Vleft.resize(NX, NY, NZ);
    Vright.resize(NX, NY, NZ);
    V.resize(NX, NY, NZ);

    a = abs(xright);
    if (a <= 1 || abs(xleft) != abs(xright)) {
        print("Error:: doubleWell :: Choose |xleft|=|xright| > 1 ");
        exit(EXIT_FAILURE);
    }

    b = (pow(a, 4) - 2 * a * a + 1) / (a * a - 1);
    RUNTIME::LOG_FILE.out << "Potential::doubleWell : (a, b)= (" << a << ", " << b << ")"
                          << std::endl;

    for (size_t i = 0; i < NX; i++) {
        for (size_t j = 0; j < NY; j++) {
            for (size_t k = 0; k < NZ; k++) {
                double x = X(i), y = Y(j), z = Z(k);
                double vl = 0.5 * V0 *
                            (pow(x - xleft, 2) + pow(kappa * (y - yleft), 2) +
                             pow(lambda * (z - zleft), 2));
                double vr = 0.5 * V0 *
                            (pow(x - xright, 2) + pow(kappa * (y - yright), 2) +
                             pow(lambda * (z - zright), 2));
                Vleft(i, j, k)  = vl;
                Vright(i, j, k) = vr;

                if (x <= -1 / a) {
                    V(i, j, k) = vl;
                } else if (abs(x) < 1 / a) {
                    V(i, j, k) =
                        0.5 * V0 *
                        (b * (1 - x * x) + kappa * kappa * y * y + lambda * lambda * z * z);
                } else if (x >= 1 / a) {
                    V(i, j, k) = vr;
                }
            }
        }
    }
}
#endif

#if OPTICAL_LATTICE_POTENTIAL
void Potential::opticalLattice::calcPotential() {
    double a_unit = a * 1e-9;
    double len    = Trap::lengthScale / a_unit;
    double er     = 0.5 * pow(M_PI * len, 2);  // recoil energy
    V.resize(NX, NY, NZ);
    for (size_t i = 0; i < NX; i++) {
        for (size_t j = 0; j < NY; j++) {
            for (size_t k = 0; k < NZ; k++) {
                V(i, j, k) = V0 * er *
                             (pow(cos(M_PI * X(i) * len), 2) + pow(cos(M_PI * Y(j) * len), 2) +
                              pow(cos(M_PI * Z(k) * len), 2));
            }
        }
    }
}

void Potential::opticalLattice::readInputs() {
    readVal(Potential::opticalLattice::a, "Potential::opticalLattice::a");
    readVal(Potential::opticalLattice::V0, "Potential::opticalLattice::V0");
}
#endif
