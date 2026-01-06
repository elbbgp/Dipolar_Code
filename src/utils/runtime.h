#pragma once
#include <fstream>
#include <string>
#include <unordered_map>

#include "reader.h"

using std::string;

namespace RUNTIME {
extern outFile LOG_FILE;
extern std::unordered_map<string, string> inputData;
}  // namespace RUNTIME
