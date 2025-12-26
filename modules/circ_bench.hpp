#ifndef CIRC_BENCH_HPP
#define CIRC_BENCH_CPP

#include <types/parameter.hpp>


#include <map>
#include <string>
#include <vector>
#include <iostream>
#include <fstream>
#include <sstream>
#include <cstdlib>  // For popen()
#include <cstdio>   // For fprintf()
#include <filesystem>  // C++17 feature for directory listing
#include <cmath>

using std::multimap;
using std::string;
namespace fs = std::filesystem;

// Data structure for a time series point
struct DataPoint {
    double time;
    double value;
};

struct Attribute{
    std::string attribute;
    int index;
    double time;  // rounded to 3 decimals
    double value;
};

// int circ_bench(const Parameter *p_param, double Rsas, double Csas, double Rsat, double Csat);
std::vector<std::vector<DataPoint>> circ_bench(const Parameter *p_param, double Rsas, double Csas, double Lsas, double Rsat, double Csat, double Lsat, double Rsar, double Rscp, double Rsvn, double Csvn, double Elvmax, double Elvmin, double meanABP, double sys_time, double dias_time, bool saved_flag);
void end_of_cycle_funct(short *pace_count);
int call_circ_bench(double Rsas, double Csas, double Lsas, double Rsat, double Csat, double Lsat);

#endif
