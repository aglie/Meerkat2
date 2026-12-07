// Checks that the HDF5 frame loader hands out the frame it says it does.
//
// Frames are numbered from 1, as in XDS: frame n is dataset index n-1. The test writes a small
// stack in which every pixel at index i holds 100 + i, then walks the loader over it: frame n
// must hold 100 + n - 1. The loader this guards against prefetched current_frame_number, which
// happened to give that mapping for increment 1 only: with RECONSTRUCT_EVERY_NTH_FRAME 2 it
// paired every frame with the pixels of the frame before, and the default LAST_FRAME ran past
// the end of the dataset.
//
// The loader reads ahead on a second thread, and the HDF5 library is not thread-safe, so the
// mask loaded right after the loader is constructed used to collide with that first read about
// half the time. That is exercised repeatedly here.
//
// Also checks the .mrk side: FIRST_FRAME / LAST_FRAME default to the whole dataset (1..n), a
// range outside it (including frame 0) is an error that names it, and so is a missing dataset.
//
//     meerkat2-test-hdf5-loader [scratch directory]      (exit code 0 = pass)

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <utility>
#include <string>
#include <vector>

#include "H5Cpp.h"
#include "ImageLoaderFactory.h"
#include "ReconstructionParameters.h"
#include "misc.h"

using std::string;

static int failures = 0;

#define CHECK(cond, what)                                                       \
    do {                                                                        \
        if (!(cond)) {                                                          \
            std::cerr << "FAIL " << __LINE__ << ": " << what << std::endl;      \
            ++failures;                                                         \
        }                                                                       \
    } while (0)

static const char* DATASET = "/entry/data/data";
static const int N_FRAMES = 7, HEIGHT = 3, WIDTH = 4;

// uint16, like the Lima/Eiger stacks this was found on; the reader converts to int32.
static void write_stack(const string& filename) {
    H5::H5File file(filename, H5F_ACC_TRUNC);
    H5::Group entry = file.createGroup("/entry");
    H5::Group data = file.createGroup("/entry/data");
    hsize_t dims[3] = {N_FRAMES, HEIGHT, WIDTH};
    H5::DataSpace space(3, dims);
    H5::DataSet ds = file.createDataSet(DATASET, H5::PredType::NATIVE_UINT16, space);
    std::vector<uint16_t> values(N_FRAMES * HEIGHT * WIDTH);
    for (int k = 0; k < N_FRAMES; ++k)
        for (int i = 0; i < HEIGHT * WIDTH; ++i)
            values[k * HEIGHT * WIDTH + i] = 100 + k;
    ds.write(values.data(), H5::PredType::NATIVE_UINT16);
}

static void write_mask(const string& filename) {
    H5::H5File file(filename, H5F_ACC_TRUNC);
    hsize_t dims[2] = {HEIGHT, WIDTH};
    H5::DataSpace space(2, dims);
    H5::DataSet ds = file.createDataSet("data", H5::PredType::NATIVE_INT32, space);
    std::vector<int> ones(HEIGHT * WIDTH, 1);
    ds.write(ones.data(), H5::PredType::NATIVE_INT32);
}

static ReconstructionParameters params(const string& h5, size_t first, size_t last, size_t increment) {
    ReconstructionParameters par;
    par.data_filename_template = h5;
    par.hdf5_dataset_name = DATASET;
    par.first_image = first;
    par.last_image = last;
    par.frame_increment = increment;
    return par;
}

// Walks the loader and returns the frame numbers it visited; checks pixels against numbers.
static std::vector<int> walk(const ReconstructionParameters& par) {
    std::vector<int> visited;
    auto loader = createImageLoader(par);
    CHECK(loader->nx() == HEIGHT && loader->ny() == WIDTH, "frame dimensions");
    while (loader->load_next_frame()) {
        const int n = loader->current_frame_no();
        visited.push_back(n);
        for (int i = 0; i < HEIGHT * WIDTH; ++i)
            if (loader->current_frame(i) != 100 + n - 1) {
                CHECK(false, "frame " << n << " holds the pixels of frame "
                                      << loader->current_frame(i) - 100 + 1);
                break;
            }
    }
    return visited;
}

static string write_mrk(const string& dir, const string& name, const string& h5, const string& extra) {
    const string path = dir + "/" + name;
    std::ofstream out(path);
    out << "DATA_FILE_TEMPLATE " << h5 << "\n"
        << "HDF5_DATASET_NAME " << DATASET << "\n"
        << "XPARM_FILE XPARM.XDS\n"
        << extra
        << "NUMBER_OF_PIXELS 11 11 11\n"
        << "LOWER_LIMITS -5 -5 -5\n"
        << "SYMMETRIC_LIMITS\n"
        << "OUTPUT_FILENAME out.h5\n";
    return path;
}

int main(int argc, char* argv[]) {
    const string dir = argc > 1 ? argv[1] : std::filesystem::temp_directory_path().string();
    const string h5 = dir + "/meerkat2_test_stack.h5";
    write_stack(h5);

    // Every frame.
    auto all = walk(params(h5, 1, N_FRAMES, 1));
    CHECK(all == std::vector<int>({1, 2, 3, 4, 5, 6, 7}), "frames 1..7 visited once each");

    // With a frame increment: the case the old loader got wrong.
    auto every_other = walk(params(h5, 1, N_FRAMES, 2));
    CHECK(every_other == std::vector<int>({1, 3, 5, 7}), "frames 1, 3, 5, 7 with increment 2");
    auto every_third = walk(params(h5, 2, N_FRAMES - 1, 3));
    CHECK(every_third == std::vector<int>({2, 5}), "frames 2, 5 with increment 3, range not a multiple");

    // A single frame, the last one.
    auto single = walk(params(h5, N_FRAMES, N_FRAMES, 1));
    CHECK(single == std::vector<int>({N_FRAMES}), "single frame 7");

    // Ranges outside the stack are reported, not left to HDF5.
    for (auto [first, last] : std::vector<std::pair<size_t, size_t>>{{1, N_FRAMES + 1}, {0, 3}}) {
        try {
            walk(params(h5, first, last, 1));
            CHECK(false, "frames " << first << " to " << last << " were accepted");
        } catch (const ParserError& e) {
            CHECK(e.description.find("1 to 7") != string::npos, "error names the frames held: " << e.description);
        }
    }

    // Mask loaded while the first frame is being prefetched, as main() does it.
    {
        const string mask = dir + "/meerkat2_test_mask.h5";
        write_mask(mask);
        int crashed = 0;
        for (int attempt = 0; attempt < 200; ++attempt) {
            try {
                auto loader = createImageLoader(params(h5, 1, N_FRAMES, 1));
                loader->load_mask(mask);
                while (loader->load_next_frame()) {}
            } catch (...) {
                ++crashed;
            }
        }
        CHECK(crashed == 0, "mask load collided with the frame prefetch in " << crashed << " of 200 runs");
        std::filesystem::remove(mask);
    }

    // .mrk defaults: no FIRST_FRAME / LAST_FRAME means the whole dataset, 1..n.
    std::vector<string> scratch;
    {
        scratch.push_back(write_mrk(dir, "defaults.mrk", h5, ""));
        auto par = load_refinement_parameters(scratch.back());
        CHECK(par.first_image == 1, "default FIRST_FRAME is 1, got " << par.first_image);
        CHECK(par.last_image == N_FRAMES, "default LAST_FRAME is the number of frames, got " << par.last_image);
    }
    {
        scratch.push_back(write_mrk(dir, "explicit.mrk", h5, "FIRST_FRAME 2\nLAST_FRAME 4\n"));
        auto par = load_refinement_parameters(scratch.back());
        CHECK(par.first_image == 2 && par.last_image == 4, "explicit FIRST_FRAME/LAST_FRAME kept");
    }
    {
        const string path = dir + "/no_dataset.mrk";
        scratch.push_back(path);
        std::ofstream out(path);
        out << "DATA_FILE_TEMPLATE " << h5 << "\nXPARM_FILE XPARM.XDS\nNUMBER_OF_PIXELS 11 11 11\n"
            << "LOWER_LIMITS -5 -5 -5\nSYMMETRIC_LIMITS\nOUTPUT_FILENAME out.h5\n";
        out.close();
        try {
            load_refinement_parameters(path);
            CHECK(false, "an HDF5 template without HDF5_DATASET_NAME was accepted");
        } catch (const ParserError&) {}
    }
    {
        // A dataset name that is not there is a parser error even with LAST_FRAME given.
        scratch.push_back(write_mrk(dir, "wrong_dataset.mrk", h5, "LAST_FRAME 3\n"));
        std::string text;
        { std::ifstream in(scratch.back()); std::stringstream ss; ss << in.rdbuf(); text = ss.str(); }
        text.replace(text.find(DATASET), std::string(DATASET).size(), "/no/such/data");
        std::ofstream(scratch.back()) << text;
        try {
            load_refinement_parameters(scratch.back());
            CHECK(false, "a missing HDF5 dataset was accepted");
        } catch (const ParserError&) {}
    }
    for (const auto& path : scratch)
        std::filesystem::remove(path);

    std::filesystem::remove(h5);
    if (failures == 0)
        std::cout << "meerkat2-test-hdf5-loader: all checks passed" << std::endl;
    return failures == 0 ? 0 : 1;
}
