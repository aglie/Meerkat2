//
// Created by Arkadiy Simonov on 03.10.2024.
//

#include "nanocbf/cbfframe.h"

#include "CBFImageLoader.h"
#include "misc.h"

/// Reads one frame, resolving the plain/gzipped name, or throws saying what went wrong.
///
/// A failed read used to be ignored here, which left the previous frame's data sitting in the
/// buffer and quietly merged it into the reconstruction a second time. Gzipped input adds another
/// way for a read to fail -- a truncated archive -- so it is worth stopping loudly instead.
static nanocbf::CBFFrame read_frame(const string& templated_filename) {
    const string filename = resolve_data_filename(templated_filename);
    if (filename.empty())
        throw FileNotFound(templated_filename);

    nanocbf::CBFFrame frame;
    if (!frame.read(filename))
        throw ParserError("Error: could not read \"" + filename + "\": " + frame.getError() + "\n");

    return frame;
}

CBFImageLoader::CBFImageLoader(ReconstructionParameters par) :
        AbstractImageLoader(par)
{
    //get file size
    nanocbf::CBFFrame first_frame = read_frame(current_frame_filename());
    current_frame_number-=frame_increment;

    //allocate memory
    m_dim1=first_frame.width;
    m_dim2=first_frame.height;
    initialize_buffers();
    load_frame_to_buffer();
}

void CBFImageLoader::load_frame_to_buffer() {
    next_frame_f = async(launch::async, //async|deferred
                         [=](int current_frame_number)
                         {
                             nanocbf::CBFFrame frame = read_frame(
                                     format_template(filename_template, current_frame_number + frame_increment));

                             if (frame.width != ny() || frame.height != nx())
                                 throw ParserError("Error: frame " + to_string(current_frame_number + int(frame_increment)) +
                                                   " is " + to_string(frame.width) + "x" + to_string(frame.height) +
                                                   ", but the first frame is " + to_string(ny()) + "x" + to_string(nx()) + "\n");

                             buffer = frame.data;
                         }, current_frame_number);
}

bool CBFImageLoader::load_next_frame() {
    current_frame_number += frame_increment;
    if (current_frame_number > last_frame_number)
        return false;

    next_frame_f.get();
    std::swap(data, buffer);

    if (current_frame_number+frame_increment <= last_frame_number)
        load_frame_to_buffer();

    return true;
}
