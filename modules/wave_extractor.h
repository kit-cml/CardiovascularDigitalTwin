#ifndef WAVE_EXTRACTOR_H
#define WAVE_EXTRACTOR_H

#include <iostream>
#include <fstream>
#include <vector>
#include <sstream>
#include <string>
#include <cstdlib>  // For popen()
#include <cstdio>   // For fprintf()
#include <filesystem>  // C++17 feature for directory listing
#include <cmath>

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

// Function declarations
std::tuple<std::vector<DataPoint>, double, double, double> readCSV(const std::string& filename);
std::vector<Attribute> readAttributeCSV(const std::string& filename);
// std::vector<DataPoint> readCSV(const std::string& filename, double &minValue, double &maxValue);
std::vector<DataPoint> extractSingleCycle(const std::vector<DataPoint>& data);
void plotWithGnuplot(const std::string& tension, const std::vector<DataPoint>& originalData, const std::vector<DataPoint>& extractedData, const std::string& filename);
void saveExtractedWaveToCSV(const std::string& filename, const std::vector<DataPoint>& extractedData);
std::vector<DataPoint> extractSingleCycleOptimized(const std::vector<DataPoint>& data,double& bcl);
std::vector<int> findValleys(const std::vector<DataPoint>& data, int window = 3);
std::vector<DataPoint> extractLastCycle(const std::vector<DataPoint>& data);
std::vector<int> extractDicroticFeaturesPipeline(const std::vector<DataPoint>& cycle_raw);
std::vector<DataPoint> movingAverage(const std::vector<DataPoint>& data, int window = 3);
#endif // WAVE_EXTRACTOR_H
