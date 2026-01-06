#include "readFile.h"

#include <iostream>

#if READ_GROUND_STATE_FROM_FILE
using namespace Component;
void readDataFile() {
#if NO_OF_COMPONENT == 1
    BEC1.Wavefunction.resize(Space::NX, Space::NY, Space::NZ);
    std::ifstream inputWF("groundState.data");
    // std::ifstream inputWF("finalState.data");
    if (!inputWF) {
        print("Error:: File is not found or opening");
        exit(EXIT_FAILURE);
    }
    double x, y, z, abs1, phase1;
    for (size_t i = 0; i < Space::NX; i++) {
        for (size_t j = 0; j < Space::NY; j++) {
            for (size_t k = 0; k < Space::NZ; k++) {
                ErrorCheck(inputWF.fail(),
                           "Bad input file after i = " << i << ", j = " << j << ", k = " << k);
                inputWF >> x >> y >> z >> abs1 >> phase1;
               
#if ComplexWaveFunction
                BEC1.Wavefunction(i, j, k) = abs1 * exp(dComplex(0, phase1));
              //  BEC1.Wavefunction(i, j, k) = abs1;
#else
                BEC1.Wavefunction(i, j, k) = abs1;
#endif
            }
        }
    }

#endif

#if NO_OF_COMPONENT == 2

    BEC1.Wavefunction.resize(Space::NX, Space::NY, Space::NZ);
    BEC2.Wavefunction.resize(Space::NX, Space::NY, Space::NZ);
    std::ifstream inputWF("groundState.data");
    // std::ifstream inputWF("finalState.data");
    if (!inputWF) {
        print("Error:: File is not found or opening");
        exit(EXIT_FAILURE);
    }
    double x, y, z, abs1, phase1, abs2, phase2;
    for (size_t i = 0; i < Space::NX; i++) {
        for (size_t j = 0; j < Space::NY; j++) {
            for (size_t k = 0; k < Space::NZ; k++) {
                ErrorCheck(inputWF.fail(),
                           "Bad input file after i = " << i << ", j = " << j << ", k = " << k);
                inputWF >> x >> y >> z >> abs1 >> phase1 >> abs2 >> phase2;
#if ComplexWaveFunction
                BEC1.Wavefunction(i, j, k) = abs1 * exp(dComplex(0, phase1));
                BEC2.Wavefunction(i, j, k) = abs2 * exp(dComplex(0, phase2));
#else
                BEC1.Wavefunction(i, j, k) = abs1;
                BEC2.Wavefunction(i, j, k) = abs2;
#endif
            }
        }
    }

#endif
}
#endif
