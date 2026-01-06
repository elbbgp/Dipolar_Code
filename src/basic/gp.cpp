#include "gp.h"

namespace GP {
const double dt = 0.00025;
size_t nGround  = 150000;  // willbe overwritten from input
// for study dynamics, the following values will be overwritten from input file
double timeInitial = 0, timeFinal = 1, fileSavingTimeGap = 1;
size_t getIndex1D, getIndex2D, getIndex3D;
#if DISSIPATIVE_SYSTEM
namespace Damping {
double gamma = 0;
}  // namespace Damping
#endif

}  // namespace GP

void GP::readInputs() {
    readVal(nGround, "nGround", true);
#if STUDY_BEC_DYNAMICS

    readVal(getIndex1D, "getIndex1D");
    readVal(getIndex2D, "getIndex2D");
    readVal(getIndex3D, "getIndex3D");
    readVal(timeInitial, "timeInitial");
    readVal(timeFinal, "timeFinal");
    readVal(fileSavingTimeGap, "fileSavingTimeGap");
#endif
}
