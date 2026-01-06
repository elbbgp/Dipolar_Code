#include <iomanip>

#include "main.h"

using namespace GlobalConst;
using namespace Space;
using namespace GP;
using namespace Trap;

/*************************************************************************************************
                                      Function:: initialize
 *************************************************************************************************/
void initialize() {
    using namespace Component;

    /*********************************************************************
                   Don't change the order of the following
    **********************************************************************/

    ::readFile("input.data");
    Trap::readInputs();
    GP::readInputs();
    Component::readInputs();
    ScatteringLength::readInputs();

    Space::initialize();
    Trap::initialize();
    ScatteringLength::initialize();

    /*********************************************************************
                              Harmonic Potential
    **********************************************************************/
#if ENABLE_HARMONIC_TRAP
    Potential::harmonic::lambda_x = Trap::lambda_x;
    Potential::harmonic::lambda_y = Trap::lambda_y;
    Potential::harmonic::lambda_z = Trap::lambda_z;
    Potential::harmonic::calcPotential(0.0);

#if NO_OF_COMPONENT == 1
    Trap::V1 = Potential::harmonic::V;

#elif NO_OF_COMPONENT == 2
    multiplication(Potential::harmonic::V, BEC1.atom.mass / mass0, Trap::V1);
    multiplication(Potential::harmonic::V, BEC2.atom.mass / mass0, Trap::V2);

#endif

    RUNTIME::LOG_FILE.out << "Harmonic trap enabled.\n";
#else
#if NO_OF_COMPONENT == 1
    Trap::V1.fill(0);
#elif NO_OF_COMPONENT == 2
    Trap::V1.fill(0);
    Trap::V2.fill(0);
#endif
    RUNTIME::LOG_FILE.out << "Harmonic trap is off.\n";
#endif

#if DOUBLE_WELL_POTENTIAL
    /*********************************************************************
                            Double Well Potential
    **********************************************************************/
    Potential::doubleWell::readInputs();
    Potential::doubleWell::calcPotential();
    RUNTIME::LOG_FILE.out << "Double well potential is ready to use.\n";
#endif

#if OPTICAL_LATTICE_POTENTIAL
    /*********************************************************************
                          Optical Lattice Potential
    **********************************************************************/
    Potential::opticalLattice::readInputs();
    Potential::opticalLattice::calcPotential();
    RUNTIME::LOG_FILE.out << "Optical lattice potential is ready to use.\n";
#endif

#if VORTEX_IN_BEC1 || VORTEX_IN_BEC2
    /*********************************************************************
                                  For vortex
    **********************************************************************/
    Vortices::readInputs();
    RUNTIME::LOG_FILE.out << "Vortex is enabled.\n";
#endif

#if KSPACE
    /*********************************************************************
                               Calculte K space
    **********************************************************************/
    Kspace::calcMomentumSpace();
#endif

#if DIPOLAR_BEC
    /*********************************************************************
                               For Dipolar BEC
    **********************************************************************/
    Dipolar::readInputs();
    Dipolar::initialize();
    RUNTIME::LOG_FILE.out << "Dipolar is enabled.\n";
#endif

    /*********************************************************************
          Default harmonic trial wavefunction or read data from file
    **********************************************************************/

#if !READ_GROUND_STATE_FROM_FILE
#if USE_DEFAULT_TRIAL_WAVEFUNCTION
    Wavefunction::Gaussian_2::calcWF();
#if NO_OF_COMPONENT == 1
    BEC1.Wavefunction = Wavefunction::Gaussian_2::WF;
#elif NO_OF_COMPONENT == 2
    BEC1.Wavefunction = Wavefunction::Gaussian::WF;
    BEC2.Wavefunction = Wavefunction::Gaussian::WF;
#endif
#endif
#else
    readDataFile();
#endif

#if ROTATING_BEC
    /*********************************************************************
                               For rotating BEC
    **********************************************************************/
    Rotating_BEC::initialize();
#endif

    /*********************************************************************
                       Initialize Crank-Nicolson method
    **********************************************************************/

#if NO_OF_COMPONENT == 1
    double c_par  = 1.0;
    CrankNicolson::genCoefficient(BEC1, CrankNicolson::coFirstComp, c_par);
    CrankNicolson::Vcn1 = Trap::V1;
#elif NO_OF_COMPONENT == 2
    CrankNicolson::genCoefficient(BEC1, CrankNicolson::coFirstComp);
    CrankNicolson::genCoefficient(BEC2, CrankNicolson::coSecComp);
    CrankNicolson::Vcn1 = Trap::V1;
    CrankNicolson::Vcn2 = Trap::V2;
#endif

#if JOSEPHSON_JUNCTION
    /*********************************************************************
                            For Josephson junction
    **********************************************************************/
    Josephson::readInputs();
    Josephson::initialize();
#endif

#if MAGNETIC_FIELD_GRADIENT == 1
    MagneticField::readInputs();
    MagneticField::dipoleMoment = Dipolar::dipMoment1;
    MagneticField::initialize();
    CrankNicolson::Vcn1 += MagneticField::potential;
#elif MAGNETIC_FIELD_GRADIENT == 2
    MagneticField::readInputs();
    MagneticField::dipoleMoment = Dipolar::dipMoment2;
    MagneticField::initialize();
    CrankNicolson::Vcn2 += MagneticField::potential;
#elif MAGNETIC_FIELD_GRADIENT == 3
    MagneticField::readInputs();
    MagneticField::dipoleMoment = Dipolar::dipMoment1;
    MagneticField::initialize();
    CrankNicolson::Vcn1 += MagneticField::potential;
    MagneticField::dipoleMoment = Dipolar::dipMoment2;
    MagneticField::initialize();
    CrankNicolson::Vcn2 += MagneticField::potential;
#endif
}
/***************************************************************************************************
                                     End of initialize function
****************************************************************************************************/
