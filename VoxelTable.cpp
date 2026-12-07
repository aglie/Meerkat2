//
// Created for the voxel-run reconstruction. See VoxelTable.h for the rationale.
//

#include "VoxelTable.h"
#include "Hdf5HelperFuncitons.h"
#include <H5Cpp.h>
#include <iostream>

using namespace H5;

void RowBuffer::clear() {
    h.clear(); k.clear(); l.clear();
    sum_counts.clear(); sum_corrections.clear(); n_pixels.clear();
    mean_x.clear(); mean_y.clear(); mean_frame.clear();
}

void RowBuffer::reserve(size_t n) {
    h.reserve(n); k.reserve(n); l.reserve(n);
    sum_counts.reserve(n); sum_corrections.reserve(n); n_pixels.reserve(n);
    mean_x.reserve(n); mean_y.reserve(n); mean_frame.reserve(n);
}

/// One extendible, chunked, compressed 1D dataset per table column.
class Column {
public:
    Column(H5File& file, const string& name, const DataType& type, size_t chunk)
            : type(type), n(0) {
        hsize_t dims[1] = {0};
        hsize_t maxdims[1] = {H5S_UNLIMITED};
        DataSpace space(1, dims, maxdims);

        DSetCreatPropList plist;
        hsize_t chunk_dims[1] = {chunk};
        plist.setChunk(1, chunk_dims);
        plist.setShuffle();
        plist.setDeflate(1);

        dataset = file.createDataSet(name, type, space, plist);
    }

    template<typename T>
    void append(const vector<T>& data) {
        if (data.empty())
            return;

        hsize_t new_size[1] = {n + data.size()};
        dataset.extend(new_size);

        DataSpace fspace = dataset.getSpace();
        hsize_t offset[1] = {n};
        hsize_t count[1] = {data.size()};
        fspace.selectHyperslab(H5S_SELECT_SET, count, offset);

        DataSpace mspace(1, count);
        dataset.write(data.data(), type, mspace, fspace);

        n += data.size();
    }

private:
    DataSet dataset;
    DataType type;
    hsize_t n;
};

class TableWriter {
public:
    TableWriter(const string& filename, size_t chunk)
            : file(filename, H5F_ACC_TRUNC),
              h(file, "voxel_h", PredType::NATIVE_INT16, chunk),
              k(file, "voxel_k", PredType::NATIVE_INT16, chunk),
              l(file, "voxel_l", PredType::NATIVE_INT16, chunk),
              sum_counts(file, "sum_counts", PredType::NATIVE_FLOAT, chunk),
              sum_corrections(file, "sum_corrections", PredType::NATIVE_FLOAT, chunk),
              n_pixels(file, "n_pixels", PredType::NATIVE_UINT32, chunk),
              mean_x(file, "mean_x", PredType::NATIVE_FLOAT, chunk),
              mean_y(file, "mean_y", PredType::NATIVE_FLOAT, chunk),
              mean_frame(file, "mean_frame", PredType::NATIVE_FLOAT, chunk)
    {}

    void append(const RowBuffer& b) {
        h.append(b.h); k.append(b.k); l.append(b.l);
        sum_counts.append(b.sum_counts);
        sum_corrections.append(b.sum_corrections);
        n_pixels.append(b.n_pixels);
        mean_x.append(b.mean_x);
        mean_y.append(b.mean_y);
        mean_frame.append(b.mean_frame);
    }

    H5File file;

private:
    Column h, k, l, sum_counts, sum_corrections, n_pixels, mean_x, mean_y, mean_frame;
};

VoxelRunTable::VoxelRunTable(const ReconstructionParameters& par)
        : runs(par.number_of_pixels[0] * par.number_of_pixels[1] * par.number_of_pixels[2]),
          size{par.number_of_pixels[0], par.number_of_pixels[1], par.number_of_pixels[2]},
          gap_frames(par.run_gap_frames),
          max_pixels_per_run(par.max_pixels_per_run),
          n_rows(0), n_rejected(0)
{
    buffer.reserve(buffer_rows);
    {
        // Created while the frame loader's first prefetch may be in flight; see hdf5_mutex().
        std::lock_guard<std::recursive_mutex> lock(hdf5_mutex());
        writer.reset(new TableWriter(par.output_filename, 1u << 16));
    }
}

VoxelRunTable::~VoxelRunTable() {
    // Closing the file is HDF5 work too. On the normal path no frame is being read by now, but
    // when an exception unwinds out of the frame loop the loader's prefetch may still be running.
    std::lock_guard<std::recursive_mutex> lock(hdf5_mutex());
    writer.reset();
}

void VoxelRunTable::close_run(size_t v) {
    OpenRun& r = runs[v];

    // Voxels sitting on the rotation axis barely move through reciprocal space, so the same
    // patch of detector points at them for the whole sweep and they accumulate absurd pixel
    // counts from what is effectively one measurement. Throw those away.
    bool keep = (max_pixels_per_run == 0 || r.n_pixels <= max_pixels_per_run);

    if (keep) {
        const size_t li = v % size[2];
        const size_t ki = (v / size[2]) % size[1];
        const size_t hi = v / (size[2] * size[1]);

        buffer.h.push_back(int16_t(hi));
        buffer.k.push_back(int16_t(ki));
        buffer.l.push_back(int16_t(li));
        buffer.sum_counts.push_back(float(r.sum_counts));
        buffer.sum_corrections.push_back(r.sum_corrections);
        buffer.n_pixels.push_back(r.n_pixels);
        // Count-weighted centroid. Intensity weighting would bias it towards the Bragg side
        // of the voxel; could be revisited if the corrections ever vary sharply within a run.
        const float inv_n = 1.0f / float(r.n_pixels);
        buffer.mean_x.push_back(r.sum_x * inv_n);
        buffer.mean_y.push_back(r.sum_y * inv_n);
        buffer.mean_frame.push_back(r.sum_frame * inv_n);

        ++n_rows;
        if (buffer.size() >= buffer_rows)
            flush_buffer();
    } else {
        ++n_rejected;
    }

    r = OpenRun();
}

void VoxelRunTable::flush_buffer() {
    // Called inside the frame loop, while the next frame is being read on the prefetch thread.
    std::lock_guard<std::recursive_mutex> lock(hdf5_mutex());
    writer->append(buffer);
    buffer.clear();
}

void VoxelRunTable::finish(const ReconstructionParameters& par) {
    for (size_t v = 0; v < runs.size(); ++v)
        if (runs[v].n_pixels != 0)
            close_run(v);

    flush_buffer();

    std::lock_guard<std::recursive_mutex> lock(hdf5_mutex());
    H5File& f = writer->file;
    writeVector<reciprocal_fractional_t, 3>(f, "lower_limits", const_cast<reciprocal_fractional_t*>(par.lower_limits));
    writeVector<reciprocal_fractional_t, 3>(f, "step_sizes", const_cast<reciprocal_fractional_t*>(par.step_sizes));
    writeVector<float, 6>(f, "unit_cell", const_cast<float*>(par.exp.cell));
    writeConstant<int>(f, "is_direct", 0);
    writeConstant<int>(f, "number_of_pixels_h", int(size[0]));
    writeConstant<int>(f, "number_of_pixels_k", int(size[1]));
    writeConstant<int>(f, "number_of_pixels_l", int(size[2]));
    writeConstant<int>(f, "run_gap_frames", gap_frames);
    writeConstant<int>(f, "max_pixels_per_run", int(max_pixels_per_run));
    writeConstant<int>(f, "first_frame", int(par.first_image));
    writeConstant<int>(f, "last_frame", int(par.last_image));
}
