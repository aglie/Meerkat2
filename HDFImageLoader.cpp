//
// Created by Arkadiy Simonov on 03.10.2024.
//

#include "HDFImageLoader.h"
#include "Hdf5HelperFuncitons.h"
#include "misc.h"
#include <memory>
#include <sstream>

// Frames of an HDF5 stack are numbered from 1, as XDS numbers them: frame n is index n-1 along the
// dataset's first axis. FIRST_FRAME / LAST_FRAME and the starting frame of an XPARM.XDS written by
// XDS for the same stack therefore all mean the same thing, and the XPARM is used unedited.
HDF5ImageLoader::HDF5ImageLoader(ReconstructionParameters par) :
    AbstractImageLoader(par), reader(par.data_filename_template, par.hdf5_dataset_name) {

    // Checked here rather than left to HDF5, whose "Out of range" exception from the prefetch
    // thread says nothing about which frames were asked for.
    const size_t n_frames = reader.no_frames();
    if (par.first_image < 1 || par.last_image > n_frames || par.first_image > par.last_image) {
        std::ostringstream message;
        message << "Error: frames " << par.first_image << " to " << par.last_image
                << " were requested, but " << par.data_filename_template << ":" << par.hdf5_dataset_name;
        if (n_frames == 0)
            message << " holds no frames." << std::endl;
        else
            message << " holds frames 1 to " << n_frames
                    << " (frames are numbered from 1, as in XDS)." << std::endl;
        throw ParserError(message.str());
    }

    // The constructor prefetches FIRST_FRAME; load_frame_to_buffer always fetches the frame after
    // current_frame_number, so step back one increment first.
    current_frame_number-=frame_increment;

    //allocate memory
    m_dim1=reader.dim1();
    m_dim2=reader.dim2();
    initialize_buffers();

    load_frame_to_buffer();
}

bool HDF5ImageLoader::load_next_frame() {
    //TODO: here if there are no frames in the file, increment file number

    current_frame_number+=frame_increment;
    if (current_frame_number > last_frame_number)
        return false;

    next_frame_f.get();
    std::swap(data, buffer);

    if (current_frame_number + frame_increment <= last_frame_number)
        load_frame_to_buffer();

    return true;
}

void HDF5ImageLoader::load_frame_to_buffer() {
    next_frame_f = async(launch::async, //async|deferred
                         [=](int current_frame_number)
                         {
                             // The frame *after* current_frame_number, as in CBFImageLoader: the
                             // buffer is swapped in at the next load_next_frame, once the frame
                             // number has been advanced to it. Frame n is dataset index n-1.
                             std::lock_guard<std::recursive_mutex> lock(hdf5_mutex());
                             reader.read_frame(current_frame_number + int(frame_increment) - 1, buffer.data());
                         }, current_frame_number);
}