//
// Created by Arkadiy on 09/09/2016.
//

#include "Corrections.h"

#include "Geometry.h"

#include <sstream>

struct EnergyAttenuationLine {
    float energy, attenuation;
};

struct MaterialAttenuationParameters {
    float density;
    vector<EnergyAttenuationLine> mass_attenuation_coefficients;
};

const MaterialAttenuationParameters air_attenuation_params = {
        1.205e-03,
        {{1.00000e-03, 3.606e+03},
         {1.50000e-03, 1.191e+03},
         {2.00000e-03, 5.279e+02},
         {3.00000e-03,1.625e+02},
         {3.20290e-03,1.340e+02},
         {3.20290e-03, 1.485e+02},
         {4.00000e-03, 7.788e+01},
         {5.00000e-03, 4.027e+01},
         {6.00000e-03, 2.341e+01},
         {8.00000e-03, 9.921e+00},
         {1.00000e-02, 5.120e+00},
         {1.50000e-02, 1.614e+00},
         {2.00000e-02, 7.779e-01},
         {3.00000e-02, 3.538e-01},
         {4.00000e-02, 2.485e-01},
         {5.00000e-02, 2.080e-01},
         {6.00000e-02, 1.875e-01},
         {8.00000e-02, 1.662e-01},
         {1.00000e-01, 1.541e-01},
         {1.50000e-01, 1.356e-01},
         {2.00000e-01, 1.233e-01},
         {3.00000e-01, 1.067e-01},
         {4.00000e-01, 9.549e-02},
         {5.00000e-01, 8.712e-02},
         {6.00000e-01, 8.055e-02},
         {8.00000e-01, 7.074e-02},
         {1.00000e+00, 6.358e-02},
         {1.25000e+00, 5.687e-02},
         {1.50000e+00, 5.175e-02},
         {2.00000e+00, 4.447e-02},
         {3.00000e+00, 3.581e-02},
         {4.00000e+00, 3.079e-02},
         {5.00000e+00, 2.751e-02},
         {6.00000e+00, 2.522e-02},
         {8.00000e+00, 2.225e-02},
         {1.00000e+01, 2.045e-02},
         {1.50000e+01, 1.810e-02},
         {2.00000e+01, 1.705e-02}}
};
const MaterialAttenuationParameters silicon_attenuation_params = {
        2.33,
        {{1.00000E-03, 1.570E+03},
         {1.50000E-03, 5.355E+02},
         {1.83890E-03, 3.092E+02},
         {1.83890E-03, 3.192E+03},
         {2.00000E-03, 2.777E+03},
         {3.00000E-03, 9.784E+02},
         {4.00000E-03, 4.529E+02},
         {5.00000E-03, 2.450E+02},
         {6.00000E-03, 1.470E+02},
         {8.00000E-03, 6.468E+01},
         {1.00000E-02, 3.389E+01},
         {1.50000E-02, 1.034E+01},
         {2.00000E-02, 4.464E+00},
         {3.00000E-02, 1.436E+00},
         {4.00000E-02, 7.012E-01},
         {5.00000E-02, 4.385E-01},
         {6.00000E-02, 3.207E-01},
         {8.00000E-02, 2.228E-01},
         {1.00000E-01, 1.835E-01},
         {1.50000E-01, 1.448E-01},
         {2.00000E-01, 1.275E-01},
         {3.00000E-01, 1.082E-01},
         {4.00000E-01, 9.614E-02},
         {5.00000E-01, 8.748E-02},
         {6.00000E-01, 8.077E-02},
         {8.00000E-01, 7.082E-02},
         {1.00000E+00, 6.361E-02},
         {1.25000E+00, 5.688E-02},
         {1.50000E+00, 5.183E-02},
         {2.00000E+00, 4.480E-02},
         {3.00000E+00, 3.678E-02},
         {4.00000E+00, 3.240E-02},
         {5.00000E+00, 2.967E-02},
         {6.00000E+00, 2.788E-02},
         {8.00000E+00, 2.574E-02},
         {1.00000E+01, 2.462E-02},
         {1.50000E+01, 2.352E-02},
         {2.00000E+01, 2.338E-02}}};

const MaterialAttenuationParameters helium_attenuation_params = {
        1.785e-04,
        {{1.00000E-03, 6.084E+01},
         {1.50000E-03, 1.676E+01},
         {2.00000E-03, 6.863E+00},
         {3.00000E-03, 2.007E+00},
         {4.00000E-03, 9.329E-01},
         {5.00000E-03, 5.766E-01},
         {6.00000E-03, 4.195E-01},
         {8.00000E-03, 2.933E-01},
         {1.00000E-02, 2.476E-01},
         {1.50000E-02, 2.092E-01},
         {2.00000E-02, 1.960E-01},
         {3.00000E-02, 1.838E-01},
         {4.00000E-02, 1.763E-01},
         {5.00000E-02, 1.703E-01},
         {6.00000E-02, 1.651E-01},
         {8.00000E-02, 1.562E-01},
         {1.00000E-01, 1.486E-01},
         {1.50000E-01, 1.336E-01},
         {2.00000E-01, 1.224E-01},
         {3.00000E-01, 1.064E-01},
         {4.00000E-01, 9.535E-02},
         {5.00000E-01, 8.707E-02},
         {6.00000E-01, 8.054E-02},
         {8.00000E-01, 7.076E-02},
         {1.00000E+00, 6.362E-02},
         {1.25000E+00, 5.688E-02},
         {1.50000E+00, 5.173E-02},
         {2.00000E+00, 4.422E-02},
         {3.00000E+00, 3.503E-02},
         {4.00000E+00, 2.949E-02},
         {5.00000E+00, 2.577E-02},
         {6.00000E+00, 2.307E-02},
         {8.00000E+00, 1.940E-02},
         {1.00000E+01, 1.703E-02},
         {1.50000E+01, 1.363E-02},
         {2.00000E+01, 1.183E-02}}};

/// Linear attenuation coefficient of `material` at `wavelength`, in mm^-1.
float attenuation_coefficient(string material, float wavelength) {
    //TODO: add new mediums as needed. In the last years we have never measured in helium
    MaterialAttenuationParameters mat;
    if(material == "Air") {
        mat=air_attenuation_params;
    } else if(material == "Silicon") {
        mat=silicon_attenuation_params;
    }else if(material == "Helium") {
        mat=helium_attenuation_params;
    }else {
        throw runtime_error("Material is unknown: " + material);
    }

    const float density = mat.density;
    vector<EnergyAttenuationLine> mass_attenuation_coefficients = mat.mass_attenuation_coefficients;

    float etw = 1.23985e-2; //[Mev*Angstroem]
    float photon_energy = etw / wavelength;

    if(photon_energy < begin(mass_attenuation_coefficients)->energy)
        throw ValueOutsideRange();
    auto last = end(mass_attenuation_coefficients) - 1;
    if(photon_energy > last->energy)
        throw ValueOutsideRange();

    // BUG (identified 2026-09-02, see BUGS_IDENTIFIED.md #2): this interpolates
    // mu/rho LINEARLY IN ENERGY, but mu/rho falls roughly as E^-3 between
    // absorption edges, so the table's coarse spacing makes the linear chord sit
    // well above the true curve in the middle of an interval.  Measured error
    // against log-log interpolation of the same table:
    //     0.827 A (14.99 keV)  +0.2 %   <- sits on the 15 keV node, harmless
    //     0.700 A (17.71 keV) +12.4 %
    //     0.500 A (24.80 keV) +23.1 %
    //     1.000 A (12.40 keV) +25.1 %
    // The fix is log-log interpolation (linear in log(E) vs log(mu/rho)), which
    // is how these tables are meant to be read:
    //     ln(m) = ln(m_l) + (ln(E)-ln(E_l)) * (ln(m_r)-ln(m_l))/(ln(E_r)-ln(E_l))
    // Not changed yet because every dataset processed so far is at 0.827 A,
    // where the two agree; changing it now would silently shift those.
    //make linear interpolation between nearest points
    auto right = begin(mass_attenuation_coefficients);
    while(right->energy<photon_energy)
        ++right;

    auto left = right - 1;
    auto dE_val = photon_energy - left->energy;
    auto dE_step = right->energy - left->energy;

    auto interpolated_value = (right->attenuation * dE_val + left->attenuation * (dE_step-dE_val))/dE_step;

    return 0.1 * density * interpolated_value;   // cm^-1 -> mm^-1
}

float transmission(string material, float wavelength, float path_length) {
    return exp(-attenuation_coefficient(material, wavelength) * path_length);
}

/// The silicon absorption coefficient actually in use: the .mrk override if one
/// was given, otherwise the built-in table.  One place, so the startup report
/// and the per-pixel correction can never disagree.
float detector_attenuation_coefficient(ExperimentalParameters & experiment) {
    if (experiment.detector_absorption_coefficient > 0)
        return experiment.detector_absorption_coefficient;
    return attenuation_coefficient("Silicon", experiment.wavelength);
}

float calculate_correction_coefficient(ExperimentalParameters & experiment, int x, int y) {
/*
 * def correction_coefficients(h, instrument_parameters, medium, polarization_factor, polarization_plane_normal,
                            wavelength, wavevector):

    [_, scattering_vector_mm, unit_scattering_vector] = det2lab_xds(h, 0, **instrument_parameters)
    mu = air_absorption_coefficient(medium, wavelength)
    air_absorption = np.exp(
        -mu * np.sqrt(np.sum(scattering_vector_mm ** 2, axis=0)))  #check along which dimension. should be of size




    polarization_plane_normal = np.array(polarization_plane_normal)
    polarization_plane_normal = polarization_plane_normal / np.linalg.norm(polarization_plane_normal)  # just in case
    polarization_plane_other_comp = np.cross(polarization_plane_normal, wavevector.T)
    polarization_plane_other_comp = polarization_plane_other_comp / np.linalg.norm(polarization_plane_other_comp)
    polarization_correction = (1 - polarization_factor) * (
        1 - np.dot(polarization_plane_normal, unit_scattering_vector) ** 2) + \
                              polarization_factor * (
                                  1 - np.dot(polarization_plane_other_comp, unit_scattering_vector) ** 2)

    #% solid angle correction
    direct_beam_direction = wavevector.T / np.linalg.norm(wavevector)
    solid_angle_correction = np.dot(direct_beam_direction, unit_scattering_vector) ** 3

    corrections = solid_angle_correction * polarization_correction * air_absorption


    return corrections

 */

    auto scattering_vector_mm = real_space_scattering_vector(experiment,x,y);
    auto unit_scattering_vector = scattering_vector_mm.normalized();


// TODO: CHECK THIS: it works differently than in MEERKAT1. it seems correct there not here! Is it possible the polarization plane components get scrumbled somewhere?
    auto air_transmission = transmission("Air", experiment.wavelength, scattering_vector_mm.norm());
    auto polarization_plane_normal=experiment.polarization_plane_normal.normalized();
    // A vector perpendicular to polarization plane and the wavevector

    auto polarization_plane_other_comp = polarization_plane_normal.cross(experiment.wavevector).normalized();
    auto polarization_correction =
            (1 - experiment.polarization_factor) * (1 - square(polarization_plane_normal.dot(unit_scattering_vector))) +
            experiment.polarization_factor * (1 - square(polarization_plane_other_comp.dot(unit_scattering_vector)));

    auto cos_detected_ray_angle = abs(experiment.detector_normal.normalized().dot(unit_scattering_vector));
    auto solid_angle_correction = pow(cos_detected_ray_angle,3);

    auto res = solid_angle_correction * polarization_correction * air_transmission;

    if (experiment.detector=="Pilatus_Si") {
        auto ray_len_in_detector = experiment.detector_thickness/cos_detected_ray_angle;

        auto pilatus_photon_efficiency =
                1 - exp(-detector_attenuation_coefficient(experiment) * ray_len_in_detector);
        res*=pilatus_photon_efficiency;
    }

    return res;

    //TODO: Get a Bragg datasets for testing the corrections
    //TODO: Get a lot of air scattering from synchrotron to test the corrections
}

/// What Meerkat2 is about to do to the detector efficiency, in words, for the
/// startup banner.  Printed rather than assumed because the whole class of bug
/// in BUGS_IDENTIFIED.md #1 was a correction that was skipped in silence.
string describe_detector_correction(ExperimentalParameters & experiment) {
    ostringstream o;
    o.precision(6);
    if (experiment.detector.empty()) {
        o << "WARNING: no DETECTOR given, so the sensor quantum-efficiency\n"
             "         correction is NOT applied.  On a 0.45 mm silicon Pilatus at\n"
             "         0.827 A that leaves a smooth 1.39x radial ramp in the output,\n"
             "         which is degenerate with a Debye-Waller factor.  Add\n"
             "             DETECTOR Pilatus_Si\n"
             "             DETECTOR_THICKNESS <mm, from the frame header>\n"
             "         or DETECTOR None to say you meant it.";
        return o.str();
    }
    if (experiment.detector == "None") {
        o << "Detector sensor efficiency: NOT corrected (DETECTOR None).";
        return o.str();
    }
    float mu = detector_attenuation_coefficient(experiment);
    float t = experiment.detector_thickness;
    o << "Detector sensor efficiency: " << experiment.detector
      << ", thickness " << t << " mm, mu = " << mu << " /mm"
      << (experiment.detector_absorption_coefficient > 0 ? " (given)" : " (from the built-in table)")
      << "\n    QE = 1-exp(-mu*t/cos(2theta)) = " << (1 - exp(-mu * t))
      << " at 2theta=0 and " << (1 - exp(-mu * t / cos(60 * PI_F / 180))) << " at 2theta=60 deg"
      << "\n    Pin DETECTOR_ABSORPTION_COEFFICIENT (= XDS's SILICON) to the value your"
         "\n    integration program uses, or the two will differ by a ramp in 2theta.";
    if (t <= 0)
        o << "\nWARNING: DETECTOR_THICKNESS is " << t << " -- the correction will do nothing.";
    return o.str();
}
