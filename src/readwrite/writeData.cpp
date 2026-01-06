
#include "writeData.h"

#include <fstream>
#include <iomanip>

#include "dipolar.h"

#define STR(x) #x
#define PRINT_GP_OPTIONS(out, x) out << #x << " " << STR(x) << std::endl

using namespace std;

using namespace GP;

void writeInitial(ofstream &fOut) {
    using namespace Component;
    using namespace ScatteringLength;
    using namespace GP;

    PRINT_GP_OPTIONS(fOut, REAL_TIME_PROPAGATION);
    PRINT_GP_OPTIONS(fOut, IMAGINARY_TIME_PROPAGATION);

    fOut << setfill('.') << setw(95) << " " << endl;

    fOut << "Trap config, Radial Frequency = " << Trap::frequency
         << ",\nlambda_x = " << Trap::lambda_x << ", lambda_y = " << Trap::lambda_y
         << ", lambda_z = " << Trap::lambda_z << "\n"
         << "dt = " << GP::dt << "\n"
         << "x = [" << Space::minX << ", " << Space::maxX << "] with dx = " << Space::dx
         << " and NX = " << Space::NX << "\n"
         << "y = [" << Space::minY << ", " << Space::maxY << "] with dy = " << Space::dy
         << " and NY = " << Space::NY << "\n"
         << "z = [" << Space::minZ << ", " << Space::maxZ << "] with dz = " << Space::dz
         << " and NZ = " << Space::NZ << "\n"
         << "nGround = " << GP::nGround << "\n"
         << setfill('.') << setw(95) << " " << setfill(' ') << "\n"

#if NO_OF_COMPONENT == 1
         << BEC1.atom.number << " number of " << BEC1.atom.name << " atoms with mass "
         << BEC1.atom.mass << "\n"
         << "Characteristic Length = " << Trap::lengthScale << "\n"
         << "Scattering lengths are, a11 = " << a11 << ", g11 = " << g11 << "\n";
#elif NO_OF_COMPONENT == 2
         << BEC1.atom.number << " number of " << BEC1.atom.name << " atoms with mass "
         << BEC1.atom.mass << "\n"
         << BEC2.atom.number << " number of " << BEC2.atom.name << " atoms with mass "
         << BEC2.atom.mass << "\n"
         << "Mass ratio = " << Trap::massRatio << "\n"
         << "Characteristic Length = " << Trap::lengthScale << "\n"
         << "Scattering lengths are, a11 = " << a11 << ", a12 = " << a12 << ", a21 = " << a21
         << ", a22 = " << a22 << "\n"
         << "g11 = " << g11 << ", g12 = " << g12 << ", g21 = " << g21 << ", g22 = " << g22 << "\n";
#endif

#if DIPOLAR_BEC == 3
    using namespace Dipolar;
    fOut << "Dipole moment 1 = " << dipMoment1 << ", dipole moment 2 = " << dipMoment2 << "\n"
         << "Dipolar interaction, gDD11 = " << gDD11 << ", gDD12 = " << gDD12
         << ", gDD21 = " << gDD21 << ", gDD22 = " << gDD22 << "\n"
         << "aDD11 = "
         << (BEC1.atom.mass * GlobalConst::AMU / 3) * (1E-7 / GlobalConst::BohrRad) *
                pow(GlobalConst::BohrMagneton * Dipolar::dipMoment1 / GlobalConst::hbar, 2)
         << " Bohr radius,   "
         << "aDD22 = "
         << (BEC2.atom.mass * GlobalConst::AMU / 3) * (1E-7 / GlobalConst::BohrRad) *
                pow(GlobalConst::BohrMagneton * Dipolar::dipMoment2 / GlobalConst::hbar, 2)
         << " Bohr radius\n";
#elif DIPOLAR_BEC == 1
  using namespace Dipolar::LHY;
    fOut << "BEC1 is Dipolar. Dipole moment = " << Dipolar::dipMoment1
         << "\nDipolar interaction, gDD11 = " << Dipolar::gDD11 << "\n"
         << "aDD11 = "
         << (BEC1.atom.mass * GlobalConst::AMU / 3) * (1E-7 / GlobalConst::BohrRad) *
                pow(GlobalConst::BohrMagneton * Dipolar::dipMoment1 / GlobalConst::hbar, 2)
     << " Bohr radius\n" << "LHY Coeff: Gamma "  << gamma11 << "\n";

#elif DIPOLAR_BEC == 2
    fOut << "BEC2 is Dipolar. Dipole moment = " << Dipolar::dipMoment2
         << "\n Dipolar interaction, gDD22 = " << Dipolar::gDD22 << "\n"
         << "aDD22 = "
         << (BEC2.atom.mass * GlobalConst::AMU / 3) * (1E-7 / GlobalConst::BohrRad) *
                pow(GlobalConst::BohrMagneton * Dipolar::dipMoment2 / GlobalConst::hbar, 2)
         << " Bohr radius\n";
#endif

#if STUDY_BEC_DYNAMICS
    fOut << "Dynamics :: from " << timeInitial * Trap::timeTrapFrame << " to "
         << timeFinal * Trap::timeTrapFrame << "\n"
         << "Max time iteration is " << int((timeFinal - timeInitial) / GP::dt) << "\n"
         << "File saving time gap is " << fileSavingTimeGap << "\n";
#endif

    fOut << setfill('.') << setw(95) << " " << setfill(' ') << endl;
}

void writeInfo(ofstream &fOut, string iden, string state, double &nc, double &mu, double &en,
               double &psi0, double &rmsR, bool title) {
    if (title == true) {
        fOut << setw(15) << "  " << setw(4) << "WF" << setw(15) << "Norm" << setw(15)
             << "Chem. Pot." << setw(15) << "Energy" << setw(15) << "|psi(x=0)|^2" << setw(15)
             << "rms Rad\n"
             << setfill('.') << setw(95) << " " << setfill(' ') << endl;
    }
    fOut << setw(15) << left << state << right << setw(4) << iden << setw(15) << nc << setw(15)
         << mu << setw(15) << en << setw(15) << psi0 << setw(15) << rmsR << endl;
}
