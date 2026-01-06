#include <fstream>
#include <iomanip>
#include <iostream>

#include "main.h"

using std::endl;
using std::left;
using std::ofstream;
using std::right;
using std::setw;

int main() {
    ofstream inFileSample("sample_input.data");
    inFileSample << "#                      Input file                          # \n";
    inFileSample << "#              Comments start with #                      # \n";
    inFileSample << "#          Each input can be separated by ','             # \n";
    inFileSample << "#           input keys are case-sensitive                 # \n";
    inFileSample << "#.........................................................# \n\n";
#if FREQUENCY_INPUT_BY_VALUE
    inFileSample << "omega_x=  ,    omega_y=  ,   omega_z=     \n\n";
    
#else
    inFileSample << "lambda_x=  ,    lambda_y=  , lambda_z=  ,   frequency=     \n\n";
    inFileSample << "V_D=     # Height of the potential \n\n";
    inFileSample << "WD=     # Width of the potential \n\n";
    inFileSample << "DD=     # tilt of the potential \n";

#endif
#if NO_OF_COMPONENT == 1
    inFileSample << "a11=     #scattering length in Bohr radius\n";
    inFileSample << "BEC1.atom.name=  ,   BEC1.atom.mass= ,    BEC1.atom.number=  \n\n";
#elif NO_OF_COMPONENT == 2
    inFileSample << "a11=  ,  a12=  , a21=  , a22=   #scattering length in Bohr radius\n\n";
    inFileSample << "BEC1.atom.name=  ,   BEC1.atom.mass= ,    BEC1.atom.number=  \n\n";
    inFileSample << "BEC2.atom.name=  ,   BEC2.atom.mass= ,    BEC2.atom.number=  \n\n";
#endif

#if DIPOLAR_BEC == 3
    inFileSample << "Dipolar::dipMoment1=  # Dipole moment of BEC1 in Bohr Magneton  \n";
    inFileSample << "Dipolar::dipMoment2=  # Dipole moment of BEC2 in Bohr Magneton \n\n";
#elif DIPOLAR_BEC == 1
    inFileSample << "Dipolar::dipMoment1=  # Dipole moment of BEC1 in Bohr Magneton  \n\n";
#elif DIPOLAR_BEC == 2
    inFileSample << "Dipolar::dipMoment2=  # Dipole moment of BEC2 in Bohr Magneton  \n\n";
#endif

#if DOUBLE_WELL_POTENTIAL
    inFileSample << "Potential::doubleWell::V0=         \n";
    inFileSample << "Potential::doubleWell::xright=     \n";
    inFileSample << "Potential::doubleWell::xleft=      \n\n";
#endif

#if OPTICAL_LATTICE_POTENTIAL
    inFileSample << "Optical_Lattice::a=  , Optical_Lattice::V0=    # Optical lattice  \n\n";
#endif

#if STUDY_BEC_DYNAMICS
    inFileSample << "getIndex1D=   , getIndex2D=     getIndex3D=           \n\n";
    inFileSample << "timeInitial=  , timeFinal=   , fileSavingTimeGap=  \n\n";
#endif

#if JOSEPHSON_JUNCTION
    inFileSample << "Josephson::Rabi = \n\n";
#endif

#if ROTATING_BEC
    inFileSample << "Rotating_BEC::Omega = \n\n";
#endif

#if MAGNETIC_FIELD_GRADIENT
    inFileSample << "MagneticField::fieldGradient =    # in units of Gauss/cm \n\n";
#endif

#if PADDLE_POTENTIAL
    inFileSample << "Paddle::paddleA.V0=  , Paddle::paddleA.d=   , Paddle::paddleA.eta=  \n\n";
    inFileSample << "Paddle::paddleA.omegaP=  , Paddle::paddleA.direction=   \n\n";
    inFileSample << "Paddle::paddleA.xp0=  , Paddle::paddleA.yp0=   \n\n";
#endif
    std::cout << "Sample input file is generated\n rename it to input.data and fill.\n ";
    inFileSample.close();
    exit(EXIT_SUCCESS);
}
