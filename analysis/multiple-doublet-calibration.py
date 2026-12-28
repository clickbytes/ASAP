"""P-0041 synthetic doublet calibration identifiability and precision."""

import json

import numpy as np


PAIR_WAVELENGTHS = {
    "NeIII": (3869.86, 3968.59),
    "OIII": (4960.295, 5008.239),
    "OI": (6302.046, 6365.535),
    "NII": (6549.86, 6585.271),
}
SETS = (("OIII",), ("OIII", "NII"), ("NeIII", "OIII", "NII"), tuple(PAIR_WAVELENGTHS))
DISTINCT_ERRORS = {"NeIII": (0.03, 0.10), "OIII": (0.04, 0.02), "OI": (0.05, 0.12), "NII": (0.08, 0.03)}
ARC_CENTERS = np.array([4000, 5500, 8000])


def calibration_basis(wavelength):
    return np.column_stack((np.ones(len(wavelength)), wavelength / 5500, ((wavelength - 5500) / 1000)**2))


def log_ratio(wavelength):
    return np.log(np.diff(wavelength)[0] / wavelength.sum())


def line_response(pair, redshift):
    observed = np.asarray(PAIR_WAVELENGTHS[pair]) * (1 + redshift)
    inverse_gap = 1 / np.diff(observed)[0]
    inverse_sum = 1 / observed.sum()
    gradient = np.array([-inverse_gap - inverse_sum, inverse_gap - inverse_sum])
    basis = calibration_basis(observed)
    response = gradient @ basis
    step = 1e-4
    check = np.array([
        (log_ratio(observed + perturbation * step) - log_ratio(observed - perturbation * step)) / (2 * step)
        for perturbation in basis.T
    ])
    discrepancy = np.max(np.abs(response - check))
    assert discrepancy < 1e-8 and abs(response[1]) < 1e-12
    response[1] = 0.0  # exact common-scale cancellation
    return gradient, response, float(discrepancy)


def projected(signal, nuisance, fixed_information):
    left, singular, _ = np.linalg.svd(nuisance, full_matrices=False)
    threshold = max(nuisance.shape) * np.finfo(float).eps * singular[0]
    rank = int(np.sum(singular > threshold))
    basis = left[:, :rank]
    remaining = signal - basis @ (basis.T @ signal)
    information = float(remaining @ remaining)
    identified = information > fixed_information * 1e-24
    return {
        "nuisance_rank": rank,
        "fraction_of_fixed_calibration_information": information / fixed_information if identified else 0.0,
        "one_sigma_ln_q": 1 / np.sqrt(information) if identified else None,
    }


def evaluate(redshift, pairs, error_regime):
    gradients, responses, errors = zip(*(line_response(pair, redshift) for pair in pairs))
    deviations = np.asarray([
        np.linalg.norm(gradient * np.asarray(DISTINCT_ERRORS[pair] if error_regime == "unequal" else (0.02, 0.02)))
        for pair, gradient in zip(pairs, gradients)
    ])
    signal = 1 / deviations
    nuisance = np.asarray(responses) / deviations[:, None]
    fixed = float(signal @ signal)
    free = projected(signal, nuisance, fixed)
    if len(pairs) == 1:
        assert free["fraction_of_fixed_calibration_information"] == 0
    with_arc = {}
    with_intrinsic_offsets = {}
    for arc_error in (0.01, 0.05):
        joint_signal = np.concatenate((signal, np.zeros(len(ARC_CENTERS))))
        joint_calibration = np.vstack((nuisance, calibration_basis(ARC_CENTERS) / arc_error))
        arc_result = projected(joint_signal, joint_calibration, fixed)
        assert arc_result["fraction_of_fixed_calibration_information"] + 1e-12 >= free["fraction_of_fixed_calibration_information"]
        with_arc[str(arc_error)] = arc_result
        ionic = np.vstack((np.diag(1 / deviations), np.zeros((len(ARC_CENTERS), len(pairs)))))
        unconstrained_ions = projected(joint_signal, np.column_stack((joint_calibration, ionic)), fixed)
        assert unconstrained_ions["fraction_of_fixed_calibration_information"] == 0
        with_intrinsic_offsets[str(arc_error)] = unconstrained_ions
    return {
        "redshift": redshift,
        "pairs": pairs,
        "centroid_error_regime": error_regime,
        "max_derivative_error_per_A": max(errors),
        "fixed_calibration_one_sigma_ln_q": 1 / np.sqrt(fixed),
        "free_calibration": free,
        "arc_constrained_calibration": with_arc,
        "free_ion_offsets_with_arcs": with_intrinsic_offsets,
    }


if __name__ == "__main__":
    report = {
        "protocol": "P-0041",
        "scope": "Synthetic common log-doublet-separation signal",
        "vacuum_reference_wavelengths_A": PAIR_WAVELENGTHS,
        "arc_wavelengths_A": ARC_CENTERS.tolist(),
        "equal_error_A": 0.02,
        "unequal_errors_A": DISTINCT_ERRORS,
        "designs": [evaluate(z, pairs, regime)
                    for z in (0.02, 0.10, 0.22) for pairs in SETS for regime in ("equal", "unequal")],
    }
    print(json.dumps(report, indent=2, allow_nan=False))
