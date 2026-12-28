// Exploratory local identifiability control for one synthetic decay ratio.
// No empirical abundances, ages, production ratios, or nuclear responses enter.

const LN10 = Math.LN10;

const input = {
  scope: "synthetic local Gaussian control; no empirical fit",
  rate_A_per_Gyr: 0.2,
  rate_B_per_Gyr: 0.05,
  response_A: 1,
  response_B: -1,
  reference_age_Gyr: 8,
  reference_production_ratio: 2,
  probe_perturbation: 0.1,
  line_sigma_A_dex: 0.04,
  line_sigma_B_dex: 0.03,
  line_correlation: 0.5,
  independent_prior_correlation_age_production: 0,
};

const deltaRate = input.rate_A_per_Gyr - input.rate_B_per_Gyr;
const responseRate =
  input.rate_A_per_Gyr * input.response_A -
  input.rate_B_per_Gyr * input.response_B;
const thetaSensitivity = responseRate * input.reference_age_Gyr;
const pMean = Math.log(input.reference_production_ratio);
const observedRatioVarianceDex2 =
  input.line_sigma_A_dex ** 2 +
  input.line_sigma_B_dex ** 2 -
  2 * input.line_correlation * input.line_sigma_A_dex * input.line_sigma_B_dex;
const observedRatioSigmaLn = LN10 * Math.sqrt(observedRatioVarianceDex2);

function predictLogRatio(productionLogRatio, ageGyr, theta) {
  return (
    productionLogRatio -
    deltaRate * ageGyr -
    responseRate * ageGyr * theta
  );
}

function effectiveVariance(ageSigmaGyr, productionSigmaDex, correlation = 0) {
  const productionSigmaLn = LN10 * productionSigmaDex;
  const crossCovariance =
    correlation * productionSigmaLn * ageSigmaGyr;
  const projectedNuisanceVariance =
    productionSigmaLn ** 2 +
    deltaRate ** 2 * ageSigmaGyr ** 2 -
    2 * deltaRate * crossCovariance;
  return observedRatioSigmaLn ** 2 + projectedNuisanceVariance;
}

function scenario(name, ageSigmaGyr, productionSigmaDex) {
  const variance = effectiveVariance(
    ageSigmaGyr,
    productionSigmaDex,
    input.independent_prior_correlation_age_production,
  );
  const sigmaTheta = Math.sqrt(variance) / Math.abs(thetaSensitivity);
  const observedLogRatio = predictLogRatio(
    pMean,
    input.reference_age_Gyr,
    input.probe_perturbation,
  );
  const thetaEstimate =
    (pMean - deltaRate * input.reference_age_Gyr - observedLogRatio) /
    thetaSensitivity;
  const halfWidth95 = 1.96 * sigmaTheta;
  return {
    name,
    age_prior_sigma_Gyr: ageSigmaGyr,
    production_prior_sigma_dex: productionSigmaDex,
    marginalized_log_ratio_variance: variance,
    theta_estimate_from_noiseless_mock: thetaEstimate,
    theta_sigma_local: sigmaTheta,
    theta_95_half_width_local: halfWidth95,
    expected_probe_snr: input.probe_perturbation / sigmaTheta,
    local_95_interval_contains_zero:
      thetaEstimate - halfWidth95 <= 0 && thetaEstimate + halfWidth95 >= 0,
  };
}

function normalMatrixDeterminant(ageSigmaGyr, productionSigmaLn) {
  const w = 1 / observedRatioSigmaLn ** 2;
  const h = [1, -deltaRate, -thetaSensitivity];
  const prior = [
    Number.isFinite(productionSigmaLn) && productionSigmaLn > 0
      ? 1 / productionSigmaLn ** 2
      : 0,
    Number.isFinite(ageSigmaGyr) && ageSigmaGyr > 0
      ? 1 / ageSigmaGyr ** 2
      : 0,
    0,
  ];
  const matrix = Array.from({ length: 3 }, (_, i) =>
    Array.from({ length: 3 }, (_, j) =>
      (i === j ? prior[i] : 0) + w * h[i] * h[j],
    ),
  );
  return (
    matrix[0][0] *
      (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1]) -
    matrix[0][1] *
      (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0]) +
    matrix[0][2] *
      (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
  );
}

function test() {
  let count = 0;
  const check = (condition, name) => {
    count += 1;
    if (!condition) throw new Error(`analytic check failed: ${name}`);
  };
  const close = (a, b, tol = 1e-11) =>
    Math.abs(a - b) <= tol * Math.max(1, Math.abs(a), Math.abs(b));

  const lineCov = [
    [input.line_sigma_A_dex ** 2,
      input.line_correlation * input.line_sigma_A_dex * input.line_sigma_B_dex],
    [input.line_correlation * input.line_sigma_A_dex * input.line_sigma_B_dex,
      input.line_sigma_B_dex ** 2],
  ];
  const directRatioVariance =
    lineCov[0][0] + lineCov[1][1] - 2 * lineCov[0][1];
  check(close(observedRatioVarianceDex2, directRatioVariance), "line covariance projection");
  check(
    lineCov[0][0] * lineCov[1][1] - lineCov[0][1] ** 2 >= 0,
    "line covariance is positive semidefinite",
  );
  check(deltaRate > 0 && responseRate > 0, "synthetic rates and response signs");
  check(close(thetaSensitivity, 2), "dimensionless perturbation sensitivity");

  const theta1 = -0.04;
  const age1 = 7.5;
  const logRatio1 = predictLogRatio(pMean, age1, theta1);
  const theta2 = 0.08;
  const age2 = 9.25;
  const production2 =
    logRatio1 + (deltaRate + responseRate * theta2) * age2;
  check(
    close(predictLogRatio(production2, age2, theta2), logRatio1),
    "free production gives exact ratio degeneracy",
  );

  const theta3 = 0.02;
  const age3 =
    age1 *
    (deltaRate + responseRate * theta1) /
    (deltaRate + responseRate * theta3);
  check(
    close(predictLogRatio(pMean, age3, theta3), logRatio1),
    "free age gives exact ratio degeneracy",
  );
  check(age3 > 0, "age-degenerate solution remains physical in the toy");

  const scenarios = [
    scenario("reference priors", 0.8, 0.1),
    scenario("tighter independent age", 0.25, 0.1),
    scenario("tighter production ratio", 0.8, 0.03),
    scenario("both tightened", 0.25, 0.03),
    scenario("exact age, finite production", 0, 0.1),
    scenario("finite age, exact production", 0.8, 0),
    scenario("both exact; line noise only", 0, 0),
  ];
  check(
    scenarios.every((s) => Number.isFinite(s.theta_sigma_local)),
    "proper age and production constraints give finite local uncertainty",
  );
  check(
    scenarios[3].theta_sigma_local < scenarios[0].theta_sigma_local,
    "tightening both independent priors improves precision",
  );
  check(
    scenarios[1].theta_sigma_local < scenarios[0].theta_sigma_local &&
      scenarios[2].theta_sigma_local < scenarios[0].theta_sigma_local,
    "tightening either prior cannot worsen local precision",
  );
  check(
    close(scenarios[6].theta_sigma_local, observedRatioSigmaLn / Math.abs(thetaSensitivity)),
    "exact-age and production limit reaches measurement floor",
  );
  check(
    scenarios.every((s) => close(s.theta_estimate_from_noiseless_mock, input.probe_perturbation)),
    "noiseless synthetic alternatives recover the injected parameter",
  );
  check(
    normalMatrixDeterminant(0.8, LN10 * 0.1) > 0,
    "both finite priors make the local normal matrix full rank",
  );
  check(
    close(normalMatrixDeterminant(Number.POSITIVE_INFINITY, LN10 * 0.1), 0) &&
      close(normalMatrixDeterminant(0.8, Number.POSITIVE_INFINITY), 0),
    "either missing nuisance prior leaves a rank defect",
  );
  const expectedIndependentVariance =
    observedRatioSigmaLn ** 2 + (LN10 * 0.1) ** 2 + deltaRate ** 2 * 0.8 ** 2;
  check(
    close(effectiveVariance(0.8, 0.1, 0), expectedIndependentVariance),
    "independent age and production variance projection",
  );
  check(
    effectiveVariance(0.8, 0.1, 0.5) > 0 &&
      effectiveVariance(0.8, 0.1, 0.5) < expectedIndependentVariance,
    "correlated nuisance projection remains positive and uses covariance",
  );

  return { tests_passed: count, scenarios };
}

const result = test();
console.log(
  JSON.stringify(
    {
      schema: "asap-clock-identifiability-control/1",
      scope: input.scope,
      model: {
        equation:
          "ln(R_obs)=ln(R0)-(lambda_A-lambda_B)A-(lambda_A*K_A-lambda_B*K_B)A*theta+noise",
        local_uncertainty:
          "sigma_theta^2=[sigma_line^2+Var(p-d*A)]/(A0*(lambda_A*K_A-lambda_B*K_B))^2",
        approximation:
          "Linearized at theta=0; Gaussian ratio, age and production errors; the synthetic age and production priors are independent.",
      },
      inputs: {
        ...input,
        delta_rate_per_Gyr: deltaRate,
        response_rate_per_Gyr: responseRate,
        theta_sensitivity: thetaSensitivity,
        observed_ratio_sigma_dex: Math.sqrt(observedRatioVarianceDex2),
        observed_ratio_sigma_ln: observedRatioSigmaLn,
      },
      exact_degeneracy: {
        observation_count: 1,
        local_parameter_count: 3,
        local_design_rank_without_priors: 1,
        age_prior_only: "unbounded theta: free initial production can absorb any theta",
        production_prior_only: "unbounded theta: free age can absorb any theta",
        both_priors: "finite local uncertainty; rank is full when sensitivity is nonzero",
      },
      synthetic_observation: {
        theta: input.probe_perturbation,
        null_expected_log_ratio: predictLogRatio(pMean, input.reference_age_Gyr, 0),
        probe_expected_log_ratio: predictLogRatio(
          pMean,
          input.reference_age_Gyr,
          input.probe_perturbation,
        ),
        shift_from_null_ln_ratio:
          predictLogRatio(pMean, input.reference_age_Gyr, input.probe_perturbation) -
          predictLogRatio(pMean, input.reference_age_Gyr, 0),
      },
      scenarios: result.scenarios,
      tests_passed: result.tests_passed,
    },
    null,
    2,
  ),
);
