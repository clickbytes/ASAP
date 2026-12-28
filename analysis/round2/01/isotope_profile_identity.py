"""Exact Gaussian optical-depth counterexample; all profiles synthetic."""
import json
import math
import numpy as np

c = 299792.458
shift = -2.99  # published C II 1334 isotope velocity shift
fraction = .10  # stipulated minor isotope fraction, not a measured abundance
resolution = 70000.
intrinsic_sigma = 2.0  # hypothetical km/s, not a fitted Doppler parameter
instrument_sigma = c/resolution/(2*math.sqrt(2*math.log(2)))
sigma = math.hypot(intrinsic_sigma,instrument_sigma)
x = np.linspace(-30,30,12001)
def gaussian(v,center):
    return np.exp(-.5*((v-center)/sigma)**2)/(sigma*math.sqrt(2*math.pi))
def profile(delta):
    return (1-fraction)*gaussian(x,0)+fraction*gaussian(x,delta)
isotope = profile(shift)
velocity = (1-fraction)*gaussian(x,0)+fraction*gaussian(x,shift)
assert np.array_equal(isotope,velocity)
# Instrument acts on transmitted intensity, not optical depth. Identity
# already holds before that operation, so any shared LSF preserves it.
assert np.array_equal(np.exp(-isotope),np.exp(-velocity))
# Two transitions: a common kinematic component has one velocity offset;
# isotope shifts differ. The second shift is purely hypothetical.
second_shift = 0.
second_isotope = profile(second_shift)
second_velocity = profile(shift)
centroid_contrast = fraction*(shift-second_shift)
assert abs(centroid_contrast + .299)<1e-12
# A production-unconstrained minor component can have transition-dependent
# weights. This breaks the shared-weight control and restores flexibility.
print(json.dumps({'kind':'synthetic_exact_optical_depth_identity',
 'documented_shift_km_s':shift,'resolving_power':resolution,
 'stipulated_intrinsic_sigma_km_s':intrinsic_sigma,
 'instrument_sigma_km_s':instrument_sigma,'combined_thin_profile_sigma_km_s':sigma,
 'stipulated_minor_fraction':fraction,
 'single_line_max_profile_difference':float(np.max(abs(isotope-velocity))),
 'hypothetical_second_line_shift_km_s':second_shift,
 'two_line_isotope_centroid_difference_km_s':centroid_contrast,
 'two_line_max_thin_profile_difference':float(np.max(abs(second_isotope-second_velocity))),
 'three_sigma_centroid_precision_requirement_km_s':abs(centroid_contrast)/3,
 'limits':['No photon noise or empirical detection test',
           'Multi-line discrimination requires shared component weights and ionization structure',
           'Gaussian combined width applies to optically thin approximation; saturated flux must be convolved after exponentiation',
           'Second-line isotope shift and 10% fraction are hypothetical']},indent=2))
