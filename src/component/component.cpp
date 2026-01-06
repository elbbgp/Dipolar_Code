#include "component.h"

#include "reader.h"

namespace Component {
#if NO_OF_COMPONENT == 1
Condensate BEC1;
#elif NO_OF_COMPONENT == 2
Condensate BEC1, BEC2;
#endif
}  // namespace Component

void Component::readInputs() {
#if NO_OF_COMPONENT == 1
    readVal(BEC1.atom.name, "BEC1.atom.name");
    readVal(BEC1.atom.mass, "BEC1.atom.mass");
    readVal(BEC1.atom.number, "BEC1.atom.number");
#elif NO_OF_COMPONENT == 2
    readVal(BEC1.atom.mass, "BEC1.atom.mass");
    readVal(BEC2.atom.mass, "BEC2.atom.mass");
    readVal(BEC1.atom.number, "BEC1.atom.number");
    readVal(BEC2.atom.number, "BEC2.atom.number");
    readVal(BEC1.atom.name, "BEC1.atom.name");
    readVal(BEC2.atom.name, "BEC2.atom.name");
#endif
}
