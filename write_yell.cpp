// A thin tool that writes a Yell file using meerkat2's own writing code.
//
// The python side of the project needs to emit reconstructions too, and a second
// implementation of the format would quietly drift from this one -- the two are already
// distinguishable by nothing more than whether the format string is tagged ASCII or UTF-8,
// which some viewers care about. So rather than describe the format twice, python dumps a raw
// array and this hands it to the same OutputData::save_data path that the reconstruction uses.
//
// Input is a headerless binary file:
//
//     int64   n[3]           grid dimensions
//     double  lower[3]       lower limits
//     double  step[3]        step sizes
//     double  cell[6]        unit cell
//     float   data[n0*n1*n2] the map itself, C order
//
// usage: meerkat2-write-yell input.raw output.h5

#include <cstdint>
#include <fstream>
#include <iostream>

#include "OutputData.h"
#include "ReconstructionParameters.h"

using namespace std;

template<typename T>
static void read_exactly(istream& in, T* dst, size_t count, const string& what) {
    in.read(reinterpret_cast<char*>(dst), streamsize(count * sizeof(T)));
    if (!in)
        throw runtime_error("unexpected end of input while reading " + what);
}

int main(int argc, char* argv[]) {
    if (argc != 3) {
        cout << "usage: meerkat2-write-yell input.raw output.h5" << endl;
        return 1;
    }

    try {
        ifstream in(argv[1], ios::binary);
        if (!in)
            throw FileNotFound(argv[1]);

        int64_t n[3];
        double lower[3], step[3], cell[6];
        read_exactly(in, n, 3, "dimensions");
        read_exactly(in, lower, 3, "lower limits");
        read_exactly(in, step, 3, "step sizes");
        read_exactly(in, cell, 6, "unit cell");

        for (int i = 0; i < 3; ++i)
            if (n[i] <= 0)
                throw runtime_error("grid dimensions must be positive");

        ReconstructionParameters par;
        for (int i = 0; i < 3; ++i) {
            par.number_of_pixels[i] = size_t(n[i]);
            par.lower_limits[i] = reciprocal_fractional_t(lower[i]);
            par.step_sizes[i] = reciprocal_fractional_t(step[i]);
        }
        for (int i = 0; i < 6; ++i)
            par.exp.cell[i] = float(cell[i]);

        OutputData out(par);
        const size_t total = size_t(n[0]) * size_t(n[1]) * size_t(n[2]);
        read_exactly(in, out.raw_data(), total, "map data");

        out.save_data_as_is(argv[2], par);
        cout << "wrote " << argv[2] << endl;
    } catch (const FileNotFound& e) {
        cout << "Error: file \"" << e.filename << "\" does not exist." << endl;
        return 1;
    } catch (const std::exception& e) {
        cout << "Error: " << e.what() << endl;
        return 1;
    }
    return 0;
}
