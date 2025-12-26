#include <modules/wave_extractor.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <sstream>
#include <string>
#include <cstdlib>  // For popen()
#include <cstdio>   // For fprintf()
#include <filesystem>  // C++17 feature for directory listing
#include <limits>  // For min/max values
#include <tuple>
#include <algorithm>

namespace fs = std::filesystem;


// Function to read only the first column from CSV and find min/max values
// std::vector<DataPoint> readCSV(const std::string& filename, double &minValue, double &maxValue) {
std::tuple<std::vector<DataPoint>, double, double, double> readCSV(const std::string& filename) {
    std::vector<DataPoint> data;
    std::ifstream file(filename);
    std::string line;

    // Initialize min/max with extreme values
    double minValue = std::numeric_limits<double>::max();
    double maxValue = std::numeric_limits<double>::lowest();
    double meanValue = 100;
    int count = 1;
    double sum=0;
    // Skip header line
    std::getline(file, line);

    while (std::getline(file, line)) {
        std::stringstream ss(line);
        std::string time_str, value_str;

        // Read only first and second columns
        if (std::getline(ss, time_str, ',') && std::getline(ss, value_str, ',')) {
            try {
                double time = std::stod(time_str);
                double value = std::stod(value_str);
                data.push_back({time, value});

                // Update min/max
                minValue = std::min(minValue, value);
                maxValue = std::max(maxValue, value);

                count++;
                sum+=value;
            } catch (const std::exception& e) {
                std::cerr << "Skipping line due to parse error: " << line << std::endl;
                continue;
            }
        }
    }

    meanValue = sum/count;
    file.close();
    return std::make_tuple(data, minValue, maxValue, meanValue);
}

std::vector<Attribute> readAttributeCSV(const std::string& filename){
    std::vector<Attribute> points;
    std::ifstream file(filename);
    std::string line;

    // Skip header
    std::getline(file, line);

    while (std::getline(file, line)) {
        std::istringstream ss(line);
        std::string attr, idxStr, timeStr, dataStr;

        std::getline(ss, attr, ',');
        std::getline(ss, idxStr, ',');
        std::getline(ss, timeStr, ',');
        std::getline(ss, dataStr, ',');

        Attribute dp;
        dp.attribute = attr;
        dp.index = std::stoi(idxStr);

        // Round time to 3 decimals
        dp.time = std::round(std::stod(timeStr) * 1000.0) / 1000.0;
        dp.value = std::stod(dataStr);

        points.push_back(dp);
    }
    
    file.close();
    return points;
}

// Function to extract a wave cycle using two consecutive valleys for plotting
std::vector<DataPoint> extractSingleCycleOptimized(const std::vector<DataPoint>& data,double& bcl) {
    std::vector<DataPoint> wave;

    if (data.empty()) {
        std::cerr << "Error: No data points available!" << std::endl;
        return {};
    }

    // Step 1: Identify valleys (local minima)
    std::vector<int> valleys;
    for (size_t i = 1; i < data.size() - 1; ++i) {
        if (data[i].value < data[i - 1].value && data[i].value < data[i + 1].value) {
            valleys.push_back(i);
        }
    }

    if (valleys.empty()) {
        std::cerr << "Error: No valleys found!" << std::endl;
        return {};
    }

    // Step 2: Find the lowest valley
    auto minIt = std::min_element(valleys.begin(), valleys.end(),
        [&data](int i, int j) { return data[i].value < data[j].value; });
    double lowest_valley_value = data[*minIt].value;

    // Step 3: Define threshold (lowest valley + 10)
    double threshold = lowest_valley_value + 10;

    // Step 4: Filter data under threshold
    std::vector<int> red_area_indices;
    for (size_t i = 0; i < data.size(); ++i) {
        if (data[i].value <= threshold) {
            red_area_indices.push_back(i);
        }
    }

    if (red_area_indices.empty()) {
        std::cerr << "Error: No values found under threshold!" << std::endl;
        return {};
    }

    // Step 5: Identify valleys in the red area
    std::vector<int> red_valleys;
    for (size_t i = 1; i < red_area_indices.size() - 1; ++i) {
        int idx = red_area_indices[i];
        if (data[idx].value < data[idx - 1].value && data[idx].value < data[idx + 1].value) {
            red_valleys.push_back(idx);
        }
    }

    if (red_valleys.size() < 2) {
        std::cerr << "Error: Not enough valleys found in the red area!" << std::endl;
        return {};
    }

    // Step 6: Find the two closest valleys
    int closest_pair_index = -1;
    double min_time_diff = std::numeric_limits<double>::max();
    
    for (size_t i = 0; i < red_valleys.size() - 1; ++i) {
        double time_diff = data[red_valleys[i + 1]].time - data[red_valleys[i]].time;
        if (time_diff < min_time_diff) {
            min_time_diff = time_diff;
            closest_pair_index = i;
        }
    }

    if (closest_pair_index == -1) {
        std::cerr << "Error: Unable to find closest valley pair!" << std::endl;
        return {};
    }

    int start_index = red_valleys[closest_pair_index];
    int end_index = red_valleys[closest_pair_index + 1];

    // Step 7: Extract wave data and adjust time to start from 0
    double start_time = data[start_index].time; // Reference start time

    for (int i = start_index; i <= end_index; ++i) {
        DataPoint point = {data[i].time - start_time, data[i].value}; // Adjust time
        wave.push_back(point);
    }

    // Step 8: Continue extracting if last time is lower than bcl
    while (!wave.empty() && wave.back().time < bcl) {
        if (end_index + 1 >= data.size()) {
            std::cerr << "Warning: Reached end of data before reaching bcl!" << std::endl;
            break;
        }

        ++end_index; // Move to the next data point
        double adjusted_time = data[end_index].time - start_time;

        if (adjusted_time > bcl) {
            break; // Stop if we exceed bcl
        }

        wave.push_back({adjusted_time, data[end_index].value});
    }

    // Step 9: Remove all points beyond `bcl`
    while (!wave.empty() && wave.back().time > bcl) {
        wave.pop_back(); // Remove points until last time <= bcl
    }


    return wave;
}

std::vector<DataPoint> extractSingleCycle(const std::vector<DataPoint>& data) {
    std::vector<DataPoint> wave;

    if (data.empty()) {
        std::cerr << "Error: No data points available!" << std::endl;
        return {};
    }

    // Step 1: Identify valleys (local minima)
    std::vector<int> valleys;
    for (size_t i = 1; i < data.size() - 1; ++i) {
        if (data[i].value < data[i - 1].value && data[i].value < data[i + 1].value) {
            valleys.push_back(i);
        }
    }

    if (valleys.empty()) {
        std::cerr << "Error: No valleys found!" << std::endl;
        return {};
    }

    // Step 2: Find the lowest valley
    auto minIt = std::min_element(valleys.begin(), valleys.end(),
        [&data](int i, int j) { return data[i].value < data[j].value; });
    double lowest_valley_value = data[*minIt].value;

    // Step 3: Define threshold (lowest valley + 10)
    double threshold = lowest_valley_value + 10;

    // Step 4: Filter data under threshold
    std::vector<int> red_area_indices;
    for (size_t i = 0; i < data.size(); ++i) {
        if (data[i].value <= threshold) {
            red_area_indices.push_back(i);
        }
    }

    if (red_area_indices.empty()) {
        std::cerr << "Error: No values found under threshold!" << std::endl;
        return {};
    }

    // Step 5: Identify valleys in the red area
    std::vector<int> red_valleys;
    for (size_t i = 1; i < red_area_indices.size() - 1; ++i) {
        int idx = red_area_indices[i];
        if (data[idx].value < data[idx - 1].value && data[idx].value < data[idx + 1].value) {
            red_valleys.push_back(idx);
        }
    }

    if (red_valleys.size() < 2) {
        std::cerr << "Error: Not enough valleys found in the red area!" << std::endl;
        return {};
    }

    // Step 6: Find the two closest valleys
    int closest_pair_index = -1;
    double min_time_diff = std::numeric_limits<double>::max();
    
    for (size_t i = 0; i < red_valleys.size() - 1; ++i) {
        double time_diff = data[red_valleys[i + 1]].time - data[red_valleys[i]].time;
        if (time_diff < min_time_diff) {
            min_time_diff = time_diff;
            closest_pair_index = i;
        }
    }

    if (closest_pair_index == -1) {
        std::cerr << "Error: Unable to find closest valley pair!" << std::endl;
        return {};
    }

    int start_index = red_valleys[closest_pair_index];
    int end_index = red_valleys[closest_pair_index + 1];

    // Step 7: Extract wave data and adjust time to start from 0
    double start_time = data[start_index].time; // Reference start time

    for (int i = start_index; i <= end_index; ++i) {
        DataPoint point = {data[i].time - start_time, data[i].value}; // Adjust time
        wave.push_back(point);
    }


    return wave;
}

// ----------------------------
// Valley Detection
// ----------------------------
std::vector<int> findValleys(const std::vector<DataPoint>& data, int window) {
    std::vector<int> valleys;
    for (int i = window; i < (int)data.size() - window; ++i) {
        bool isValley = true;
        for (int j = 1; j <= window; ++j) {
            if (data[i].value >= data[i - j].value || data[i].value >= data[i + j].value) {
                isValley = false;
                break;
            }
        }
        if (isValley) {
            valleys.push_back(i);
        }
    }
    return valleys;
}

// ----------------------------
// Extract Last Cycle
// ----------------------------
std::vector<DataPoint> extractLastCycle(const std::vector<DataPoint>& data) {
    auto valleys = findValleys(data, 3);
    if (valleys.size() < 2) {
        std::cerr << "Not enough valleys found.\n";
        return {};
    }

    int start = -1, end = -1;
    for (int i = valleys.size() - 2; i >= 0; --i) {
        int idx1 = valleys[i];
        int idx2 = valleys[i + 1];
        double t1 = data[idx1].time;
        double t2 = data[idx2].time;
        if (t2 - t1 >= 0.5) {  // adjust based on your data
            start = idx1;
            end = idx2;
            break;
        }
    }

    if (start == -1 || end == -1) {
        std::cerr << "No valid valley pair found.\n";
        return {};
    }

    int adjusted_start = std::max(0, start - 10);

    std::vector<DataPoint> cycle;
    double t0 = data[adjusted_start].time;
    for (int i = adjusted_start; i <= end; ++i) {
        cycle.push_back({data[i].time - t0, data[i].value});
    }

    return cycle;
}

// Smoothing (optional but helps a lot)
std::vector<DataPoint> movingAverage(const std::vector<DataPoint>& data, int window) {
    std::vector<DataPoint> smoothed = data;
    int n = data.size();
    for (int i = window; i < n - window; ++i) {
        double sum = 0;
        for (int j = -window; j <= window; ++j) {
            sum += data[i + j].value;
        }
        smoothed[i].value = sum / (2 * window + 1);
    }
    return smoothed;
}

// Main extraction logic
std::vector<int> extractDicroticFeaturesPipeline(const std::vector<DataPoint>& cycle_raw) {
    auto cycle = movingAverage(cycle_raw, 2);

    // Step 1: DBP = lowest early valley (first 1/3)
    int dbp_index = 0;
    for (int i = 1; i < (int)cycle.size() / 3; ++i) {
        if (cycle[i].value < cycle[dbp_index].value)
            dbp_index = i;
    }

    // Step 2: SBP = highest point after DBP
    int sbp_index = dbp_index;
    for (int i = dbp_index + 1; i < (int)cycle.size(); ++i) {
        if (cycle[i].value > cycle[sbp_index].value)
            sbp_index = i;
    }

    // Step 3: Dicrotic Notch = first local minimum after SBP with 2-point dip
    int notch_index = -1;
    for (int i = sbp_index + 2; i < (int)cycle.size() - 2; ++i) {
        if (cycle[i].value < cycle[i - 1].value &&
            cycle[i].value < cycle[i + 1].value &&
            cycle[i].value < cycle[i - 2].value &&
            cycle[i].value < cycle[i + 2].value) {
            notch_index = i;
            break;
        }
    }

    // Step 4: Dicrotic Peak = local maximum after notch
    int peak_index = -1;
    if (notch_index != -1) {
        for (int i = notch_index + 1; i < (int)cycle.size() - 1; ++i) {
            if ((cycle[i].value > cycle[i - 1].value &&
                cycle[i].value > cycle[i + 1].value) ||
                (cycle[i].value > cycle[i - 2].value &&
                    cycle[i].value > cycle[i + 2].value)) {
                peak_index = i;
                break;
            }
        }
    }
    return { dbp_index, sbp_index, notch_index, peak_index };
}

// Function to plot using Gnuplot without saving CSV
void plotWithGnuplot(const std::string& tension, const std::vector<DataPoint>& originalData, const std::vector<DataPoint>& extractedData, const std::string& filename) {
    FILE* gp = popen("gnuplot -persistent", "w");
    if (!gp) {
        std::cerr << "Error: Could not open Gnuplot." << std::endl;
        return;
    }

    // First Plot: Extracted Wave
    fprintf(gp, "set terminal pngcairo size 800,600\n");
    fprintf(gp, "set output '../result/figures/%s/extracted_%s.png'\n",tension.c_str(), filename.c_str());
    fprintf(gp, "set title 'Extracted Hypertension Wave'\n");
    fprintf(gp, "set xlabel 'Index'\n");
    fprintf(gp, "set ylabel 'Hypertension Amplitude'\n");
    fprintf(gp, "plot '-' using 1:2 with lines lw 4 title 'Extracted Wave'\n");

    for (const auto& dp : extractedData) {
        fprintf(gp, "%f %f\n", dp.time, dp.value);
    }
    fprintf(gp, "e\n");

    // Second Plot: Original Wave
    fprintf(gp, "set output '../result/figures/%s/original_%s.png'\n", tension.c_str(), filename.c_str());
    fprintf(gp, "set title 'Original Hypertension Wave'\n");
    fprintf(gp, "plot '-' using 1:2 with lines lw 4 title 'Original Wave'\n");

    for (const auto& dp : originalData) {
        fprintf(gp, "%f %f\n", dp.time, dp.value);
    }
    fprintf(gp, "e\n");

    fflush(gp);
    pclose(gp);
}

// New function to save the extracted wave to a CSV file
void saveExtractedWaveToCSV(const std::string& filename, const std::vector<DataPoint>& extractedData) {
    std::string savePath = "result/" + filename + ".csv";
    std::ofstream outFile(savePath);

    if (!outFile.is_open()) {
        std::cerr << "Error: Could not open file for writing: " << savePath << std::endl;
        return;
    }

    // Write header
    outFile << "Time,Value\n";
    for (const auto& dp : extractedData) {
        outFile << dp.time << "," << dp.value << "\n";
    }

    outFile.close();
    // std::cout << "Extracted wave saved to " << savePath << std::endl;
}

