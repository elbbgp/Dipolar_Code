#pragma once
#include <chrono>
#include <ctime>
#include <iostream>

namespace exectime {
using hms = std::chrono::seconds;
}  // namespace exectime
using seconds      = std::chrono::seconds;
using milliseconds = std::chrono::milliseconds;
using minutes      = std::chrono::minutes;
using microseconds = std::chrono::microseconds;
using nanoseconds  = std::chrono::nanoseconds;
template <class T = seconds>
class ExecutionTime {
   private:
    using clockHere = std::chrono::high_resolution_clock;
    // std::string retUnit(seconds t) { return (std::to_string(size_t(t.count())) + " seconds"); };

    std::string retUnit(minutes t) { return (std::to_string(size_t(t.count())) + " minutes"); };
    std::string retUnit(milliseconds t) {
        return (std::to_string(size_t(t.count())) + " milliseconds");
    };

    std::string retUnit(microseconds t) {
        return (std::to_string(size_t(t.count())) + " microseconds");
    };

    std::string retUnit(nanoseconds t) {
        return (std::to_string(size_t(t.count())) + " nanoseconds");
    };

    std::string retUnit(exectime::hms t) {
        size_t tt = t.count();
        size_t mm, hh, ss;
        std::string hrs = " hours ", mins = " minutes ", secs = " seconds ";
        if (tt >= 3600) {
            mm = tt / 60;
            ss = tt % 60;
            hh = mm / 60;
            mm = mm % 60;

            if (hh == 1) hrs = " hour ";
            if (mm == 1) mins = " minute ";
            if (ss == 1) secs = " second ";

            return std::to_string(hh) + hrs + std::to_string(mm) + mins + std::to_string(ss) + secs;
        } else if (tt >= 60 && tt < 3600) {
            mm = tt / 60;
            ss = tt % 60;
            if (mm == 1) mins = " minute ";
            if (ss == 1) secs = " second ";
            return std::to_string(mm) + mins + std::to_string(ss) + secs;
        } else {
            if (tt == 1) secs = " second ";
            return std::to_string(tt) + secs;
        }
    };

    clockHere::time_point start;
    std::string name;

   public:
    ExecutionTime(const std::string& nam = std::string("Total")) : name(nam) {
        start = clockHere::now();
    }
    void printTime(const std::string& nam = std::string(">>")) {
        T d = std::chrono::duration_cast<T>(clockHere::now() - start);
        std::cout << nam << " :: Time here: " << retUnit(d) << std::endl;
    }

    std::string duration() {
        T d = std::chrono::duration_cast<T>(clockHere::now() - start);
        return (retUnit(d));
    }

    ~ExecutionTime() {
        T d = std::chrono::duration_cast<T>(clockHere::now() - start);
        std::cout << name << " :: Total time taken: " << retUnit(d) << std::endl;
    }

    std::string timeAndDate() {
        std::time_t tNow = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
        return (std::string(std::ctime(&tNow)));
    }
};
