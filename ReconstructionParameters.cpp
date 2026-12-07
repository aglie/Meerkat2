//
// Created by Arkadiy on 09/09/2016.
//

#include <iostream>
#include <set>
#include <sstream>
#include "ReconstructionParameters.h"
#include <H5Cpp.h>


template<class T>
bool isIn(const T& target, const std::set<T>& the_set)
{
    return the_set.find(target) != the_set.end();
}

bool operator== (const ContextAroundPosition& a, const ContextAroundPosition& b) {
    return a.lines_after==b.lines_after && a.lines_before==b.lines_before && a.current_line==b.current_line && a.pos_within_current_line==b.pos_within_current_line;
}

ContextAroundPosition get_context(istream& in) {
    in.clear();


    if(in.eof())
    {
        in.clear();
        in.seekg(0,ios_base::end);
    }

    int context_position = in.tellg();
    vector<string> lines;

    in.seekg(0,ios_base::beg);

    string line;
    if(context_position==0) { //in case the line is empty
        getline(in,line);
        lines.push_back(line);
    } else
        while(int(in.tellg()) < context_position && !in.eof()) {
            getline(in,line);
            lines.push_back(line);
        }

    if(in.eof())
    {
        in.clear();
        in.seekg(0,ios_base::end);
    }

    auto current_line_no=int(lines.size())-1;

    string current_line;
    if(current_line_no>=0)
        current_line = lines[current_line_no];

    int position_within_current_line=0;
    if(in.tellg()>=0)
        position_within_current_line=current_line.length()-(int(in.tellg())-context_position);

    if (position_within_current_line<0)
        position_within_current_line=0;

    ostringstream lines_before;
    if(current_line_no==1) {
        lines_before << lines[0];
    } else if(current_line_no>1) {
        lines_before << lines[current_line_no-2] << endl << lines[current_line_no-1];
    }

    ostringstream lines_after;

    if(getline(in,line)) {
        lines_after << line;
    }
    if(getline(in,line)) {
        lines_after << endl << line;
    }

    in.seekg(context_position, ios_base::beg);
    string before=lines_before.str();
    string cur=current_line;
    string after=lines_after.str();

    ostringstream context;
    context << lines_before.str() << endl << current_line << endl;
    for(int i=0; i<position_within_current_line; ++i)
        context << " ";
    context << "^ - around here" << endl;
    context << lines_after.str();

    return ContextAroundPosition{lines_before.str(), current_line, lines_after.str(), position_within_current_line, current_line_no, context.str()};
}

bool reached_eof(const istream& in) {
    return in.rdstate() & istream::eofbit;
}
bool failed(const istream& in) {
    return in.rdstate() & (istream::badbit | istream::failbit);
}

string throw_parser_error(const string& filename, istream& in,const string& description) {
    ostringstream err_text;
    auto ctx = get_context(in);

    err_text << "Error parsing \"" << filename << "\" file" <<  " at line " << ctx.line_number << endl;

    err_text << description << ":";
    err_text << endl << endl << ctx.context << endl << endl;

    throw ParserError(err_text.str());

}

string throw_undefined_keyword(const string& filename, string keyword) {
    ostringstream err_text;
    err_text << "Error parsing \"" << filename << "\" file:" << endl;
    err_text << "keyword " << keyword << " is missing." << endl;

    throw ParserError(err_text.str());
}

string throw_error(const string& filename, string error) {
    ostringstream err_text;
    err_text << "Error parsing \"" << filename << "\" file:" << endl;
    err_text << error << endl;

    throw ParserError(err_text.str());
}

const set<string> known_xds_formats =
{" XPARM.XDS    VERSION Jun 17, 2015",
 " XPARM.XDS    VERSION Oct 15, 2015",
 " XPARM.XDS    VERSION May 1, 2016  BUILT=20160617",
 " XPARM.XDS    VERSION Nov 1, 2016  BUILT=20161205"};

void load_xparm(string filename, ExperimentalParameters & r) {
    ifstream in(filename);

    if(!in)
        throw FileNotFound(filename);

    getline(in, r.format);
    // if (!isIn(r.format, known_xds_formats))
    //     cout <<
    //     "Warning: unknown version of XPARM.XDS file. This version has not been tested yet, use Meerkat at your own risk.\n";

    //TODO: XPARM.XDS is inconsistent with GXPARM.XDS
    //TODO: XPARM has the xcenter ycenter off by +1 pixel, subtract
    //TODO: properly test it, has it improved?
    //TODO, never: load SPOT.XDS, sort only those which are indexed and rerefine orientation matrix.

    in >> r.starting_frame >> r.starting_angle >> r.oscillation_angle >>
    r.oscillation_axis[0] >> r.oscillation_axis[1] >> r.oscillation_axis[2] >>
    r.wavelength >> r.wavevector[0] >> r.wavevector[1] >> r.wavevector[2] >>
    r.space_group_nr >> r.cell[0] >> r.cell[1] >> r.cell[2] >> r.cell[3] >> r.cell[4] >> r.cell[5] >>
    r.cell_vectors(0, 0) >> r.cell_vectors(0, 1) >> r.cell_vectors(0, 2) >>
    r.cell_vectors(1, 0) >> r.cell_vectors(1, 1) >> r.cell_vectors(1, 2) >>
    r.cell_vectors(2, 0) >> r.cell_vectors(2, 1) >> r.cell_vectors(2, 2) >>
    // We are changing x and y directions because xds uses fortran array notations, while we use C
    r.number_of_detector_segments >> r.NY >> r.NX >> r.pixel_size_y >> r.pixel_size_x >>
    r.y_center >> r.x_center >> r.distance_to_detector >>
    r.detector_y[0] >> r.detector_y[1] >> r.detector_y[2] >>
    r.detector_x[0] >> r.detector_x[1] >> r.detector_x[2] >>
    r.detector_normal[0] >> r.detector_normal[1] >> r.detector_normal[2];

    if(reached_eof(in)) {
        throw_parser_error(filename, in, "Unexpected end of file");
    }
    else if(failed(in)) {
        throw_parser_error(filename, in, "Unexpected value");
    }


    for (int i = 0; i < 5; ++i)
        in >> r.detector_segment_crossection[i];
    for (int i = 0; i < 9; ++i)
        in >> r.detector_segment_geometry[i];

}




ReconstructionParameters load_refinement_parameters(string filename) {
    //ReconstructionParameters exp = load_xparm("/Users/arkadiy/ag/data/GdFe77Si13/xds/XPARM.XDS");
    ifstream in(filename);
    //in.exceptions(ifstream::failbit | ifstream::badbit); //Also unexpected end of file should be checked
    // http://www.cplusplus.com/reference/ios/ios/exceptions/

    if(!in)
        throw FileNotFound(filename);

    ReconstructionParameters par;
    bool symmetric_limits = false;
    reciprocal_fractional_t upper_limits[3];
    bool upper_limits_defined = false;

    std::string keyword;

    while (!in.eof()) {
        in >> keyword;
        if(reached_eof(in))
            break;

        if (keyword[0] == '!' || keyword[0] == '#') {
            getline(in, keyword);
            continue;
        }


        if (keyword == "DATA_FILE_TEMPLATE")
            in >> par.data_filename_template;
        else if (keyword == "MASK")
            in >> par.mask_filename;
        else if (keyword == "BACKGROUND")
            in >> par.background_filename;
        else if (keyword == "SCALES")
            in >> par.scales_filename;
        else if (keyword == "FIRST_FRAME")
            in >> par.first_image;
        else if (keyword == "LAST_FRAME")
            in >> par.last_image;
        else if (keyword == "NUMBER_OF_PIXELS")
            in >> par.number_of_pixels[0] >> par.number_of_pixels[1] >> par.number_of_pixels[2];
        else if (keyword == "LOWER_LIMITS")
            in >> par.lower_limits[0] >> par.lower_limits[1] >> par.lower_limits[2];
        else if (keyword == "UPPER_LIMITS") {
            in >> upper_limits[0] >> upper_limits[1] >> upper_limits[2];
            upper_limits_defined=true;
        } else if(keyword == "HDF5_DATASET_NAME") {
            in >> par.hdf5_dataset_name;
        }
        else if (keyword == "STEP_SIZES")
            in >> par.step_sizes[0] >> par.step_sizes[1] >> par.step_sizes[2];
        else if (keyword == "SYMMETRIC_LIMITS")
            symmetric_limits = true;
        else if (keyword == "OUTPUT_FILENAME")
            in >> par.output_filename;
        else if (keyword == "XPARM_FILE")
            in >> par.xparm_filename;
        else if (keyword == "POLARIZATION_PLANE_NORMAL")
            in >> par.exp.polarization_plane_normal[0] >> par.exp.polarization_plane_normal[1] >>
            par.exp.polarization_plane_normal[2];
            //should probably come from xds.inp. Will break encapsulation of exp otherwise
            //In general, should input file be able to override any of the parameters from XPARM.XDS? Should they be clearly separated?
            // TODO: decide the above
        else if (keyword == "POLARIZATION_FACTOR")
            in >> par.exp.polarization_factor;
        else if (keyword == "DETECTOR") {
            in >> par.exp.detector;
            // A typo here used to be silent: an unrecognised name simply meant
            // "no sensor correction", with no message.  See BUGS_IDENTIFIED.md #1.
            if (par.exp.detector != "Pilatus_Si" && par.exp.detector != "None")
                throw_parser_error(filename, in,
                    "DETECTOR must be Pilatus_Si (apply the silicon sensor "
                    "quantum-efficiency correction) or None (do not), got \""
                    + par.exp.detector + "\"");
        }
        else if (keyword == "DETECTOR_THICKNESS")
            in >> par.exp.detector_thickness;
        // XDS spells this SILICON; accept both so a .mrk and an XDS.INP can be
        // checked against each other by eye.
        else if (keyword == "DETECTOR_ABSORPTION_COEFFICIENT" || keyword == "SILICON")
            in >> par.exp.detector_absorption_coefficient;
        else if (keyword == "MICROSTEP_FRAMES")
            in >> par.microsteps[2];
        else if (keyword == "RECONSTRUCT_EVERY_NTH_FRAME")
            in >> par.frame_increment;
        else if (keyword == "OUTPUT_MODE") {
            string mode;
            in >> mode;
            if (mode == "ARRAY")
                par.output_mode = OutputMode::rebinned_array;
            else if (mode == "TABLE")
                par.output_mode = OutputMode::voxel_table;
            else
                throw_parser_error(filename, in, "OUTPUT_MODE must be ARRAY or TABLE, got \"" + mode + "\"");
        }
        else if (keyword == "RUN_GAP_FRAMES")
            in >> par.run_gap_frames;
        else if (keyword == "MAX_PIXELS_PER_RUN")
            in >> par.max_pixels_per_run;
        else {
            throw_parser_error(filename, in, "Unknown keyword \"" + keyword + "\"");
        }
        if(reached_eof(in)) {
            throw_parser_error(filename, in, "Unexpected end of file");
        }
        else if(failed(in)) {
            throw_parser_error(filename, in, "Incorrect arguments to keyword \"" + keyword + "\"");
        }
    }

    if(par.lower_limits[0]==NAN && par.lower_limits[1]==NAN && par.lower_limits[2]==NAN)
        throw_undefined_keyword(filename,"LOWER_LIMITS");

    //Most of the people will use the lower and upper limits plus the number of steps. Stepsize is something esoteric.
    // TODO: allow to define the range with lower and upper limits and Nsteps
    if (symmetric_limits)
        for (int i = 0; i < 3; ++i)
            par.step_sizes[i] = -par.lower_limits[i] * 2 / (par.number_of_pixels[i]-1);

    if(upper_limits_defined)
        for (int i = 0; i < 3; ++i)
            par.step_sizes[i] = (upper_limits[i]-par.lower_limits[i]) / (par.number_of_pixels[i]-1);

    if(par.step_sizes[0]==NAN && par.step_sizes[1]==NAN && par.step_sizes[2]==NAN)
        throw_undefined_keyword(filename,"STEP_SIZES or UPPER_LIMITS or SYMMETRIC_LIMITS");

    if(par.data_filename_template=="")
        throw_undefined_keyword(filename, "DATA_FILE_TEMPLATE");

    if(par.xparm_filename=="")
        throw_undefined_keyword(filename, "XPARM_FILE");

    for(int i=0; i<3; ++i)
        if(par.microsteps[i] <= 0)
            throw_error(filename, "MICROSTEPS must be positive");

    for(int i=0; i<2; ++i)
        if(par.microsteps[i] > 1)
            throw_error(filename, "MICROSTEPS along x and y are currently not supported");

    if(par.frame_increment <= 0)
        throw_error(filename, "RECONSTRUCT_EVERY_NTH_FRAME should be positive");

    if(par.output_mode == OutputMode::voxel_table) {
        if(par.run_gap_frames < 0)
            throw_error(filename, "RUN_GAP_FRAMES cannot be negative");

        // Microstepping copies one pixel into several voxels, so the counts stop being
        // independent Poisson samples and sqrt(sum_counts) would understate the error by
        // sqrt(MICROSTEP_FRAMES). Refuse rather than write misleading error bars.
        if(par.microsteps[2] > 1)
            throw_error(filename, "MICROSTEP_FRAMES is not supported with OUTPUT_MODE TABLE, because "
                                  "microstepping breaks the Poisson statistics the table relies on");

        // Subtracting a background per pixel would also destroy the Poisson property. The table
        // is meant to be background-corrected afterwards, from the fitted model.
        if(par.background_filename != "")
            throw_error(filename, "BACKGROUND is not supported with OUTPUT_MODE TABLE. The table stores "
                                  "raw counts so that the background can be fitted and subtracted later");

        for(int i=0; i<3; ++i)
            if(par.number_of_pixels[i] > 32767)
                throw_error(filename, "OUTPUT_MODE TABLE stores voxel indices as 16 bit integers, so "
                                      "NUMBER_OF_PIXELS must not exceed 32767");
    }

    if(is_hdf5_filename(par.data_filename_template)) {
        if(par.hdf5_dataset_name.empty())
            throw_error(filename, "DATA_FILE_TEMPLATE is an HDF5 file, so HDF5_DATASET_NAME has to name the "
                                  "[frames, height, width] dataset inside it");
        if(!file_exists(par.data_filename_template))
            throw FileNotFound(par.data_filename_template);

        // The dataset is checked here, before any loader thread exists, so that every problem with
        // it is a parser error. Read with plain H5Cpp rather than HDFDataReader, whose rank check
        // is an assert (gone in a release build) and which prints its own messages.
        const string where = "the dataset " + par.hdf5_dataset_name + " in " + par.data_filename_template;
        hsize_t dims[3] = {0, 0, 0};
        int rank = -1;
        {
            // Quiet only for this check: a missing dataset is reported below, in our words.
            H5E_auto2_t old_func;
            void* old_data;
            H5::Exception::getAutoPrint(old_func, &old_data);
            H5::Exception::dontPrint();
            struct RestorePrint {
                H5E_auto2_t f; void* d;
                ~RestorePrint() { H5::Exception::setAutoPrint(f, d); }
            } restore{old_func, old_data};
            try {
                H5::H5File file(par.data_filename_template, H5F_ACC_RDONLY);
                H5::DataSet dataset = file.openDataSet(par.hdf5_dataset_name);
                H5::DataSpace space = dataset.getSpace();
                rank = space.getSimpleExtentNdims();
                if (rank == 3)
                    space.getSimpleExtentDims(dims);
            } catch (const H5::Exception&) {
                throw_error(filename, "cannot open " + where + " (`h5ls -r` lists what is there)");
            }
        }
        if(rank != 3)
            throw_error(filename, where + " has " + to_string(rank) +
                                  " dimensions; it must be [frames, height, width]");
        const size_t n_frames = dims[0];
        if(n_frames==0)
            throw_error(filename, where + " holds no frames");

        // Frames are numbered from 1, as XDS numbers them (frame n is dataset index n-1). Without
        // LAST_FRAME, run to the end of the dataset: the file probe below would find the one file
        // on every try and run off the end.
        if(par.last_image==numeric_limits<size_t>::max())
            par.last_image = n_frames;
        if(par.first_image < 1 || par.last_image > n_frames || par.first_image > par.last_image)
            throw_error(filename, "FIRST_FRAME " + to_string(par.first_image) + " to LAST_FRAME " +
                                  to_string(par.last_image) + " is outside " + where + ", which holds frames 1 to " +
                                  to_string(n_frames) + " (numbered from 1, as in XDS)");
    }

    if(par.last_image==numeric_limits<size_t>::max()) {
        int i;
        for(i=par.first_image; i<10000; i+=par.frame_increment) {
            if(!file_exists(format_template(par.data_filename_template, i))) {
                i-=par.frame_increment;
                break;
            }
        }
        par.last_image=i;
    }

    return par;
}
// TODO: add a non-trivial check that polarization plane is normal to wavevector otherwise the P correction will fail miserably