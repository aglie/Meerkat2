//
// Created by Arkadiy on 11/03/2016.
//

#include <iostream>
#include <regex>
#include <sstream>
#include <iomanip>
#include "misc.h"

bool file_exists(const string& filename) {
    ifstream in(filename);
    return in.good();
}

/// Replaces ??? in the format file with the image number. Example whatever???.cbf, 2 -> whatever002.cbf
string format_template(string format, size_t N) {
    smatch m;
    regex r("\\?+");

    bool found = regex_search(format, m, r);
    if(!found) {
        return format; //do not change anything
    }

    ostringstream formatted_n;

    formatted_n << setfill('0') << setw(m.length()) << N;

    return regex_replace(format, r, formatted_n.str());
    }

    vector<float> load_scales(const string& filename) {
    if (filename == "")
        return {};

    ifstream in(filename);
    if (!in)
        throw FileNotFound(filename);

    vector<float> scales;
    string line;
    while (getline(in, line)) {
        stringstream ss(line);
        string value;
        while (getline(ss, value, ',')) {
            if (value.empty()) continue;
            try {
                scales.push_back(stof(value));
            } catch (const std::invalid_argument& e) {
                // Skip non-numeric values
            }
        }
    }
    return scales;
    }