#pragma once
#include <fstream>
#include <string>

using std::string;

void readFile(string fileName);
void readVal(int& val, string name, bool optional = false);
void readVal(size_t& val, string name, bool optional = false);
void readVal(double& val, string name, bool optional = false);
void readVal(string& val, string name, bool optional = false);

class outFile {
   public:
    std::ofstream out;
    outFile(std::string name) : out(name, std::ios::out) {}
    void write(std::string txt) { out << txt << std::endl; }
    ~outFile() { out.close(); }
};
class inFile {
   public:
    std::ofstream in;
    inFile(std::string name) : in(name, std::ios::in) {}
    ~inFile() { in.close(); }
};
