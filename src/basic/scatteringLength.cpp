#include "scatteringLength.h"

#include "component.h"
#include "globalconstant.h"

namespace ScatteringLength {
double a11, a12, a21, a22, af;  // scattering lengths
double g11, g12, g21, g22;  // contact interaction
}  // namespace ScatteringLength

void ScatteringLength::readInputs() {
#if NO_OF_COMPONENT == 1
    readVal(a11, "a11");
    readVal(af, "af");
#elif NO_OF_COMPONENT == 2
    readVal(a11, "a11");
    readVal(a12, "a12");
    readVal(a21, "a21");
    readVal(a22, "a22");
#endif
}

void ScatteringLength::initialize() {
    using namespace GlobalConst;
    using namespace Component;

    static double fact = (2 * PI * BohrRad / Trap::lengthScale);
#if NO_OF_COMPONENT == 1
    size_t num1 = BEC1.atom.number;
    g11         = a11 * 2 * fact * num1;
#elif NO_OF_COMPONENT == 2
    using Trap::mass0;
    static double m1 = BEC1.atom.mass, m2 = BEC2.atom.mass;
    size_t num1 = BEC1.atom.number, num2 = BEC2.atom.number;

#if JOSEPHSON_JUNCTION
#if STUDY_BEC_DYNAMICS
    double totAtom = num1 + num2;
    num1 = totAtom, num2 = totAtom;
#endif
#endif

    g11 = a11 * 2 * fact * num1 * (mass0 / m1);
    g12 = a12 * fact * num2 * (mass0 / m1 + mass0 / m2);
    g21 = a21 * fact * num1 * (mass0 / m1 + mass0 / m2);
    g22 = a22 * 2 * fact * num2 * (mass0 / m2);
#endif
}
