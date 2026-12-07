//
// Created by Arkadiy Simonov on 03.10.2024.
//

#include "ImageLoaderFactory.h"
#include "CBFImageLoader.h"
#include "HDFImageLoader.h"
#include <filesystem>
#include <memory>

std::unique_ptr<AbstractImageLoader> createImageLoader(ReconstructionParameters par) {
    std::filesystem::path path(par.data_filename_template);

    // Frames are often archived individually as .cbf.gz. The loader inflates them on the fly, so
    // for the purpose of picking a loader the archive suffix is looked straight through. Only CBF
    // is handled this way -- a gzipped HDF5 file would have to be unpacked first, and saying so is
    // more useful than reporting the unhelpful extension ".gz".
    if (path.extension() == ".gz") {
        path = path.stem();
        if (path.extension() != ".cbf")
            throw std::runtime_error("Gzipped files are only supported for .cbf frames, got: " +
                                     par.data_filename_template);
    }

    std::string extension = path.extension().string();
    if (extension == ".cbf") {
        return std::make_unique<CBFImageLoader>(par);
        // return NULL;
    } else if (extension == ".h5" || extension == ".hdf5") {
        return std::make_unique<HDF5ImageLoader>(par);
    } else {
        throw std::runtime_error("Unsupported file type: " + extension);
    }
}