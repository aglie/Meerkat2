//
// Created by Arkadiy on 09/09/2016.
//

#ifndef MEERKAT2_CORRECTIONS_H
#define MEERKAT2_CORRECTIONS_H

#include "ReconstructionParameters.h"

float attenuation_coefficient(string material, float wavelength);   ///< mm^-1
float transmission(string material, float wavelength, float length);
/// Silicon absorption coefficient in use: the DETECTOR_ABSORPTION_COEFFICIENT
/// override if given, else the built-in table at this wavelength.
float detector_attenuation_coefficient(ExperimentalParameters & exp);
/// Human-readable summary of the sensor correction, for the startup banner.
string describe_detector_correction(ExperimentalParameters & exp);
float calculate_correction_coefficient(ExperimentalParameters & exp, int x, int y);

#endif //MEERKAT2_CORRECTIONS_H
