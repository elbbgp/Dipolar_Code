#include "wavefunction.h"

#include <random>

using namespace Space;
using GlobalConst::PI;

namespace Wavefunction {
namespace Gaussian {
Array<3, double> WF;
double x0 = 0, y0 = 0, z0 = 0;
}  // namespace Gaussian

// Gaussian wavefunction with random phase
namespace Gaussian_2 {
Array<3, dComplex> WF;
double x0 = 0, y0 = 0, z0 = 0;
}  // namespace Gaussian_2
}  // namespace Wavefunction

void Wavefunction::Gaussian::calcWF() {
    WF.resize(NX, NY, NZ);
    double lambda_x = Trap::lambda_x;
    double lambda_y = Trap::lambda_y;
    double lambda_z = Trap::lambda_z;
    double l_k =3.0;
    double factor = pow(lambda_x * lambda_y * lambda_z / (PI * PI * PI), 0.25);
    for (size_t i = 0; i < NX; i++) {
        for (size_t j = 0; j < NY; j++) {
            for (size_t k = 0; k < NZ; k++) {
              //  WF(i, j, k) = tanh(20.0*(X(i) - x0)) * factor * exp(-0.5 * (lambda_x * pow(X(i) - x0, 2) +
              //                                     lambda_y * pow(Y(j) - y0, 2) +
              //                                     lambda_z * pow(Z(k) - z0, 2)));
              double temp1  = cos(2.0*M_PI*X(i)/l_k) + cos(M_PI*( X(i) + sqrt(3) * Y(j))/l_k) + cos(M_PI * ( -X(i) + sqrt(3) * Y(j))/ l_k) + 0.001;
              double temp2 = temp1 * exp(-0.01 * (pow(X(i) - x0, 2) + pow(Y(j) - y0, 2)));
              WF(i, j, k) = temp2 * exp(-0.5 * lambda_x * lambda_x * pow(Z(k) - z0, 2));                                     
            }
        }
    }
}

void Wavefunction::Gaussian_2::calcWF() {
    WF.resize(NX, NY, NZ);
    double kappa  = Trap::lambda_y;
    double lambda = Trap::lambda_z;
    double factor = pow(kappa * lambda / (PI * PI * PI), 0.25);

    std::random_device rd;
    std::mt19937 mt(rd());
    std::uniform_real_distribution<double> random_phase(-M_PI, M_PI);

    for (size_t i = 0; i < NX; i++) {
        for (size_t j = 0; j < NY; j++) {
            for (size_t k = 0; k < NZ; k++) {
                double temp = factor * pow(X(i), 2) *(pow(cos(2.0*M_PI*Y(j)/3.0), 2)) *
                 exp(-0.5 * (pow(X(i) - x0, 2) + kappa * pow(Y(j) - y0, 2) + lambda * pow(Z(k) - z0, 2)));
                WF(i, j, k) = temp * exp(Complex::ci * random_phase(mt));
            }
        }
    }
}
