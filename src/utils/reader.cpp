#include "reader.h"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <sstream>
#include <type_traits>

#include "runtime.h"

using std::getline;
using std::string;

namespace Input {
std::unordered_map<string, string> inputData;
}  // namespace Input
using Input::inputData;

void readFile(string inFileName) {
    std::ifstream iFile(inFileName, std::ios::in);
    if (iFile.is_open()) {
        std::string line;
        while (getline(iFile, line)) {
            line.erase(std::remove_if(line.begin(), line.end(), isspace), line.end());
            if (line[0] == '#' || line.empty()) {
                continue;
            } else if (line.find('#')) {
                line = line.substr(0, line.find('#'));
            }
            std::istringstream iss(line);
            string strr;
            while (getline(iss, strr, ',')) {
                auto delimiterPos = strr.find("=");
                auto name         = strr.substr(0, delimiterPos);
                string value      = strr.substr(delimiterPos + 1);
                if (value.find('#')) {
                    value = value.substr(0, value.find('#'));
                }
                inputData[name] = value;
                // inputData.insert(std::pair<string, string>(name, value));
            }
        }

    } else {
        std::cerr << "File " << inFileName << " not found or unable to open\n";
        exit(EXIT_FAILURE);
    }
    iFile.close();
}

// template <typename T = std::common_type<int, size_t>::type>
// void readVal(T& val, string name);

// template <typename T>
// void readVal(T& val, string name) {
//     try {
//         val = std::stoi(inputData.at(name));
//     } catch (const std::exception& e) {
//         std::cerr << e.what() << "\n"
//                   << "Input reading error for --> " << name << "\nCheck the input file." << '\n';
//         exit(EXIT_FAILURE);
//     }
// }

void readVal(int& val, string name, bool optional) {
    try {
        val = std::stoi(inputData.at(name));
    } catch (const std::exception& e) {
        if (optional == false) {
            std::cerr << e.what() << "\n"
                      << "Input reading error for --> " << name << "\nCheck the input file."
                      << '\n';
            exit(EXIT_FAILURE);
        } else {
            RUNTIME::LOG_FILE.out
                << name << " :: No value in input file and hence ignored. Set to default.\n";
        }
    }
}

void readVal(size_t& val, string name, bool optional) {
    try {
        val = std::stoul(inputData.at(name));
    } catch (const std::exception& e) {
        if (optional == false) {
            std::cerr << e.what() << "\n"
                      << "Input reading error for --> " << name << "\nCheck the input file."
                      << '\n';
            exit(EXIT_FAILURE);
        } else {
            RUNTIME::LOG_FILE.out
                << name << " :: No value in input file and hence ignored. Set to default.\n";
        }
    }
}

void readVal(double& val, string name, bool optional) {
    try {
        val = std::stod(inputData.at(name));
    } catch (const std::exception& e) {
        if (optional == false) {
            std::cerr << e.what() << "\n"
                      << "Input reading error for --> " << name << "\nCheck the input file."
                      << '\n';
            exit(EXIT_FAILURE);
        } else {
            RUNTIME::LOG_FILE.out
                << name << " :: No value in input file and hence ignored. Set to default.\n";
        }
    }
}

void readVal(string& val, string name, bool optional) {
    try {
        val = inputData.at(name);
    } catch (const std::exception& e) {
        if (optional == false) {
            std::cerr << e.what() << "\n"
                      << "Input reading error for --> " << name << "\nCheck the input file."
                      << '\n';
            exit(EXIT_FAILURE);
        } else {
            RUNTIME::LOG_FILE.out
                << name << " :: No value in input file and hence ignored. Set to default.\n";
        }
    }
}
