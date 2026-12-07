//
// Created by Arkadiy on 11/03/2016.
//

#include <iostream>
#include <regex>
#include <sstream>
#include <iomanip>
#include <filesystem>
#include "misc.h"

bool file_exists(const string& filename) {
    ifstream in(filename);
    return in.good();
}

bool is_hdf5_filename(const string& filename) {
    const string extension = std::filesystem::path(filename).extension().string();
    return extension == ".h5" || extension == ".hdf5";
}

/// Finds the file a templated frame name actually refers to, allowing for gzip archiving.
///
/// Frames are commonly kept archived one by one as .cbf.gz, and a parameter file written against
/// the plain names should keep working after somebody compresses the directory -- and equally, one
/// written against the archived names should keep working after they are unpacked. So a name that
/// is not there is retried with .gz appended, and then with .gz removed. Returns an empty string
/// when no variant exists, leaving it to the caller to report the name the user actually wrote.
string resolve_data_filename(const string& filename) {
    if (file_exists(filename))
        return filename;

    const bool is_gz = filename.size() > 3 && filename.compare(filename.size() - 3, 3, ".gz") == 0;
    const string alternative = is_gz ? filename.substr(0, filename.size() - 3) : filename + ".gz";

    if (file_exists(alternative))
        return alternative;

    return "";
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