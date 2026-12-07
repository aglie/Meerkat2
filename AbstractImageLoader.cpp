//
// Created by Arkadiy Simonov on 03.10.2024.
//

#include "AbstractImageLoader.h"
#include "Hdf5HelperFuncitons.h"

AbstractImageLoader::AbstractImageLoader(const ReconstructionParameters & par) {
    filename_template = par.data_filename_template;
    frame_increment = par.frame_increment;
    last_frame_number = par.last_image;
    current_frame_number = par.first_image;
    mask_is_defined = false;
    background_is_defined = false;
}

void AbstractImageLoader::load_mask(string mask_filename) {
    // The HDF5 loader's first frame may still be being read on the prefetch thread.
    std::lock_guard<std::recursive_mutex> lock(hdf5_mutex());
    if(mask_filename != "") {
        // load mask
        if(!file_exists(mask_filename)) {
            throw FileNotFound(mask_filename);
        }

        H5File file(mask_filename, H5F_ACC_RDONLY);
        auto sz = getDatasetDimensions(file, "data");
        if(sz[0]!=m_dim2 || sz[1]!=m_dim1) {
            std::stringstream message;
            message << "Error: incorrect mask dimensions. Expected " << m_dim1 << "x" << m_dim2 << " found " << sz[0] <<"x" << sz[1] << "." << endl;
            throw MaskError(message.str());
        }
        mask = readVector<int>(file, "data");
        mask_is_defined = true;
    }
}

void AbstractImageLoader::load_background(string background_filename) {
    std::lock_guard<std::recursive_mutex> lock(hdf5_mutex());
    if(background_filename != "") {
        // load background
        if(!file_exists(background_filename)) {
            throw FileNotFound(background_filename);
        }

        H5File file(background_filename, H5F_ACC_RDONLY);
        auto sz = getDatasetDimensions(file, "data");
        if(sz[0]!=m_dim2 || sz[1]!=m_dim1) {
            std::stringstream message;
            message << "Error: incorrect background dimensions. Expected " << m_dim1 << "x" << m_dim2 << " found " << sz[0] <<"x" << sz[1] << "." << endl;
            throw MaskError(message.str());
        }
        background = readVector<float>(file, "data");
        background_is_defined = true;
    }
}