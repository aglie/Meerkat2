//
// Voxel-run reconstruction: instead of averaging every pixel that ever hits a voxel into a
// single number, we group the pixels into "runs" -- stretches of consecutive frames during
// which the Ewald sphere is sweeping through that voxel. A voxel is generally crossed twice
// per 360 degree rotation (once on each side of the Ewald sphere), and those two crossings
// see the crystal in completely different absorption/illumination conditions, so they must
// stay separate if we want to fit corrections afterwards.
//
// Each run is emitted as one row of a table carrying enough information to redo the
// corrections later:
//
//     I = S1 / S2                and         sigma_I = sqrt(S1) / S2
//
// where S1 = sum of raw counts and S2 = sum of correction factors over the pixels of the run.
// This is the Poisson maximum-likelihood estimator: it weights each pixel by its reliability
// (see the derivation in the branch discussion). Because S1 is a sum of *raw* counts, its
// Poisson variance is simply S1 itself, so the error bar comes for free.
//

#ifndef MEERKAT2_VOXELTABLE_H
#define MEERKAT2_VOXELTABLE_H

#include "misc.h"
#include "ReconstructionParameters.h"
#include <cstdint>
#include <memory>

/// Accumulator for the run currently open on one voxel.
/// n_pixels == 0 means "no run open here", which is what zero-initialisation gives us.
struct OpenRun {
    uint64_t sum_counts;      // S1, exact integer sum of raw counts
    float sum_corrections;    // S2, sum of correction factors (frame scale folded in)
    uint32_t n_pixels;
    float sum_x, sum_y, sum_frame;
    int32_t last_frame;
};

/// Columns of the output table, buffered in memory before being appended to the HDF5 file.
struct RowBuffer {
    vector<int16_t> h, k, l;
    vector<float> sum_counts;
    vector<float> sum_corrections;
    vector<uint32_t> n_pixels;
    vector<float> mean_x, mean_y, mean_frame;

    size_t size() const { return n_pixels.size(); }
    void clear();
    void reserve(size_t n);
};

class TableWriter;

class VoxelRunTable {
public:
    explicit VoxelRunTable(const ReconstructionParameters& par);
    ~VoxelRunTable();

    /// Hot path: one pixel of one frame lands in voxel `v`.
    /// `corr` must already have the frame scale folded in (C / scale).
    inline void add(size_t v, int frame, uint32_t raw, float corr, float x, float y) {
        OpenRun& r = runs[v];
        // The voxel was measured before but the Ewald sphere has since moved away and come
        // back: that is a new, independent observation, so bank the old one and start over.
        if (r.n_pixels != 0 && frame - r.last_frame > gap_frames)
            close_run(v);

        r.sum_counts += raw;
        r.sum_corrections += corr;
        r.n_pixels += 1;
        r.sum_x += x;
        r.sum_y += y;
        r.sum_frame += float(frame);
        r.last_frame = frame;
    }

    /// Close every run still open and write the file. Call once, after the last frame.
    void finish(const ReconstructionParameters& par);

    size_t rows_written() const { return n_rows; }
    size_t rows_rejected() const { return n_rejected; }

private:
    void close_run(size_t v);
    void flush_buffer();

    vector<OpenRun> runs;
    RowBuffer buffer;
    std::unique_ptr<TableWriter> writer;

    size_t size[3];
    int gap_frames;
    uint32_t max_pixels_per_run;  // 0 = keep everything
    size_t n_rows, n_rejected;

    static const size_t buffer_rows = 1u << 20;
};

#endif //MEERKAT2_VOXELTABLE_H
