#include "dipolar.h"
#include <fftw3.h>

#include <algorithm>
#include <fstream>

#if DIPOLAR_BEC

using GlobalConst::PI;
using namespace Space;
using namespace GP;

namespace Dipolar {
Array<3, double> VDD;
double tuneAng = 0;
#if DIPOLAR_BEC == 3
double dipMoment1, dipMoment2;
double gDD11, gDD12, gDD21, gDD22;
#elif DIPOLAR_BEC == 1
double dipMoment1;
double gDD11;
#elif DIPOLAR_BEC == 2
double dipMoment2;
double gDD22;
#endif
#if DIPOLAR_CORRECTION
double Rcutoff = std::abs(std::max({0.5 * NX * dx, 0.5 * NY* dy, 0.5 * NZ* dz}));
#endif

#if LHY_CORRECTION_DIPOLAR
namespace LHY {
double gamma11, gamma22;
}
#endif

}  // namespace Dipolar

void Dipolar::readInputs() {
#if DIPOLAR_BEC == 3
    readVal(Dipolar::dipMoment1, "Dipolar::dipMoment1");
    readVal(Dipolar::dipMoment2, "Dipolar::dipMoment2");
#elif DIPOLAR_BEC == 1
    readVal(Dipolar::dipMoment1, "Dipolar::dipMoment1");
#elif DIPOLAR_BEC == 2
    readVal(Dipolar::dipMoment2, "Dipolar::dipMoment2");
#endif
    readVal(Dipolar::tuneAng, "Dipolar::tuneAngle", true);  // optional
}

void Dipolar::initialize() {
    using namespace GlobalConst;

    // double tuneFactor = 0.5 * (3 * cos(tuneAng * PI / 180) - 1);
     double tuneFactor = 1.0;
#if DIPOLAR_TYPE == MAGENETIC
    static const double fact1 = Trap::mass0;
    static const double fact2 = (1E-7 * AMU * pow((BohrMagneton / hbar), 2)) / Trap::lengthScale;
    double dipolarFactor      = fact1 * fact2 * tuneFactor;
#elif DIPOLAR_TYPE == ELECTRIC
    static const double fact1 = (Trap::mass0 / (4 * PI));
    static const double fact2 =
        (AMU * pow((electronCharge / hbar), 2)) / (lengthScale * epsilonZero);
    double dipolarFactor = fact1 * fact2 * tuneFactor;
#endif

#if DIPOLAR_BEC == 3
    size_t num1 = Component::BEC1.atom.number;
    size_t num2 = Component::BEC2.atom.number;
    gDD11       = (dipMoment1 * dipMoment1) * num1 * dipolarFactor;
    gDD12       = (dipMoment1 * dipMoment2) * num2 * dipolarFactor;
    gDD21       = (dipMoment2 * dipMoment1) * num1 * dipolarFactor;
    gDD22       = (dipMoment2 * dipMoment2) * num2 * dipolarFactor;
#elif DIPOLAR_BEC == 1
    size_t num1          = Component::BEC1.atom.number;
    gDD11                = (dipMoment1 * dipMoment1) * num1 * dipolarFactor;
#elif DIPOLAR_BEC == 2
    size_t num2 = Component::BEC2.atom.number;
    gDD22       = (dipMoment2 * dipMoment2) * num2 * dipolarFactor;
#endif

#if LHY_CORRECTION_DIPOLAR
#if DIPOLAR_BEC == 1
    static const double eddFactor =
       tuneFactor * (Component::BEC1.atom.mass * Dipolar::dipMoment1 * Dipolar::dipMoment1 / 3) *
        (1E-7 * AMU * pow((BohrMagneton / hbar), 2) / BohrRad);
    double edd = eddFactor / ScatteringLength::a11;

    static const double gammaFactor =
        ((128 * sqrt(M_PI) / 3) * (Trap::mass0 / Component::BEC1.atom.mass) *
         pow(BohrRad / Trap::lengthScale, 2.5));
    LHY::gamma11 = gammaFactor * pow(Component::BEC1.atom.number, 1.5) *
                   pow(ScatteringLength::a11, 2.5) * (1 + 1.5 * edd * edd);

#elif DIPOLAR_BEC == 2
    static const double eddFactor =
        (Component::BEC2.atom.mass * Dipolar::dipMoment2 * Dipolar::dipMoment2 / 3) *
        (1E-7 * AMU * pow((BohrMagneton / hbar), 2) / BohrRad);
    double edd = eddFactor / ScatteringLength::a22;

    static const double gammaFactor =
        ((128 * sqrt(M_PI) / 3) * (Trap::mass0 / Component::BEC2.atom.mass) *
         pow(BohrRad / Trap::lengthScale, 2.5));
    LHY::gamma22 = gammaFactor * pow(Component::BEC2.atom.number, 1.5) *
                   pow(ScatteringLength::a22, 2.5) * (1 + 1.5 * edd * edd);
#endif
#endif

    static bool calcDipPoten = true;

    if (calcDipPoten) {
        Dipolar::calcDipolarPotential(VDD);
        calcDipPoten = false;
    }
}

void Dipolar::calcDipolarPotential(Array<3, double>& VDD) {
    VDD.resize(NX, NY, NZ);

    Array<1, double> KX2(NX), KY2(NY), KZ2(NZ);
    Kspace::KX.absSquare(KX2);
    Kspace::KY.absSquare(KY2);
    Kspace::KZ.absSquare(KZ2);
    for (size_t i = 0; i < NX; i++) {
        for (size_t j = 0; j < NY; j++) {
            for (size_t k = 0; k < NZ; k++) {
                double k2         = (KX2(i) + KY2(j) + KZ2(k));
                double correction = 1;
#if DIPOLAR_CORRECTION
                double kk  = sqrt(k2);
                double kr  = kk * Dipolar::Rcutoff;
                correction = 1 + 3 * (cos(kr) / (kr * kr)) - 3 * (sin(kr) / (kr * kr * kr));
#endif
                VDD(i, j, k) = (k2 == 0) ? 0 : (4 * M_PI / 3) * (3 * KZ2(k) / k2 - 1) * correction;
            }
        }
    }
}

void Dipolar::calcFFTwaveFunction(const WF_Array3D_t& Psi, Array<3, double>& DipPsi2) {
    using Dipolar::VDD;

#if defined(_OPENMP)
    [[maybe_unused]] static bool runOnce = []() {
        if (fftw_init_threads() == 0) {
            print("FFTW threads init faild.");
            exit(EXIT_FAILURE);
        }
        fftw_plan_with_nthreads(NUMBER_OF_THREADS);
        return true;
    }();
#endif

    static Array<3, dComplex> PsiFFT(NX, NY, NZ);
    Psi.absSquare(PsiFFT);
    DipPsi2.resize(NX, NY, NZ);

    static FFT<3> waveFFT(PsiFFT, PsiFFT);
    waveFFT.executeForward();
    PsiFFT *= VDD;
    waveFFT.executeBackward();

    for (size_t j = 0; j < NY; j++) {
        for (size_t i = 0; i < NX; i++) {
            for (size_t k = 0; k < NZ; k++) {
                DipPsi2(i, j, k) = PsiFFT(i, j, k).real() / (NX * NY * NZ);
            }
        }
    }

    for (size_t j = 0; j < NY - 1; j++) {
        for (size_t k = 0; k < NZ - 1; k++) {
            DipPsi2(NX - 1, j, k) = DipPsi2(0, j, k);
        }
    }

    for (size_t i = 0; i < NX - 1; i++) {
        for (size_t k = 0; k < NZ - 1; k++) {
            DipPsi2(i, NY - 1, k) = DipPsi2(i, 0, k);
        }
        // }

        // for (size_t i = 0; i < NX - 1; i++) {
        for (size_t j = 0; j < NY - 1; j++) {
            DipPsi2(i, j, NZ - 1) = DipPsi2(i, j, 0);
        }
    }
}

void Dipolar::writeOutputs() {
    std::ofstream fOut("dipolar.info");
#if DIPOLAR_BEC == 3
    using namespace Dipolar;
    fOut << "Dipole moment 1 = " << dipMoment1 << ", dipole moment 2 = " << dipMoment2 << "\n"
         << "Dipolar interaction, gDD11 = " << gDD11 << ", gDD12 = " << gDD12
         << ", gDD21 = " << gDD21 << ", gDD22 = " << gDD22 << "\n";
#elif DIPOLAR_BEC == 1
    fOut << "BEC1 is Dipolar. Dipole moment = " << Dipolar::dipMoment1
         << "\n Dipolar interaction, gDD11 = " << Dipolar::gDD11 << "\n";
#elif DIPOLAR_BEC == 2
    fOut << "BEC2 is Dipolar. Dipole moment = " << Dipolar::dipMoment2
         << "\n Dipolar interaction, gDD22 = " << Dipolar::gDD22 << "\n";
#endif

    fOut.close();
}

#endif

// fftw_complex *in;
// in = (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * NX * NY * NZ);
// fftw_plan plan_forward = fftw_plan_dft_3d(NX, NY, NZ, in, in, FFTW_FORWARD, FFTW_ESTIMATE);
// fftw_plan plan_backward = fftw_plan_dft_3d(NX, NY, NZ, in, in, FFTW_BACKWARD, FFTW_ESTIMATE);
// for (size_t k = 0; k < NZ; k++) {
//     for (size_t j = 0; j < NY; j++) {
//         for (size_t i = 0; i < NX; i++) {
//             in[(k * NY + j) * NX + i][0] = norm(Psi(i, j, k));
//             in[(k * NY + j) * NX + i][1] = 0;
//         }
//     }
// }

// fftw_execute(plan_forward);
// for (size_t k = 0; k < NZ; k++) {
//     for (size_t j = 0; j < NY; j++) {
//         for (size_t i = 0; i < NX; i++) {
//             in[(k * NY + j) * NX + i][0] *= VDD(i, j, k);
//             in[(k * NY + j) * NX + i][1] *= VDD(i, j, k);
//         }
//     }
// }
// fftw_execute(plan_backward);

// for (size_t k = 0; k < NZ; k++) {
//     for (size_t j = 0; j < NY; j++) {
//         for (size_t i = 0; i < NX; i++) {
//             DipPsi2(i, j, k) = in[(k * NY + j) * NX + i][0] / (NX * NY * NZ);
//         }
//     }
// }

// fftw_destroy_plan(plan_forward);
// fftw_destroy_plan(plan_backward);
// fftw_free(in);
