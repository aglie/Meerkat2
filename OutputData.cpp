//
// Created by Arkadiy on 21/03/2016.
//

#include "OutputData.h"
#include "Hdf5HelperFuncitons.h"
#include <H5Cpp.h>
using namespace H5;

/// WARNING: Ruins the dataset. Should only be used before quitting the program.
void OutputData::save_data(string filename, ReconstructionParameters par) {
    for(size_t i=0; i<no_elements(); ++i)
        rebinned_data[i]/=no_pixels_rebinned[i];

    save_data_as_is(filename, par);
}

/// The one definition of what a Yell file looks like. Anything that needs to write one,
/// including the python side of the project, should come through here rather than describe
/// the format a second time.
void OutputData::save_data_as_is(string filename, const ReconstructionParameters& par) {
    //TODO: if rewrite flag - remove previous file
    std::lock_guard<std::recursive_mutex> lock(hdf5_mutex());
    H5File file( filename, H5F_ACC_TRUNC );

    hsize_t s[] = {size[0], size[1], size[2]};
    creadeAndWriteDataset<float>(file, "data", rebinned_data, 3, s);

    // Write out the grid settings
    writeVector<reciprocal_fractional_t,3> (file, "lower_limits", const_cast<reciprocal_fractional_t*>(par.lower_limits));
    writeConstant<int>(file, "is_direct", 0);
    writeVector<reciprocal_fractional_t,3>(file, "step_sizes", const_cast<reciprocal_fractional_t*>(par.step_sizes));
    writeVector<float,6> (file, "unit_cell", const_cast<float*>(par.exp.cell));
    writeYellFormatString(file);
}