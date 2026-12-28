import assert from 'node:assert/strict';

// Exploratory synthetic gas-regulator identifiability control. Abundances are
// oxygen mass fractions; with fixed hydrogen fraction they track linear O/H.
// Gas masses and oxygen inventories use arbitrary, internally consistent units.
const parameters = {
  starFormationEfficiencyPerGyr: 0.4,
  returnedFraction: 0.4,
  outflowLoading: 0.5,
  oxygenYieldPerLockedMass: 0.02,
  inflowOxygenMassFraction: 0,
  horizonGyr: 3,
};

const { starFormationEfficiencyPerGyr: epsilon, returnedFraction: returned,
  outflowLoading: eta, oxygenYieldPerLockedMass: yieldO,
  inflowOxygenMassFraction: inflowZ, horizonGyr } = parameters;
const removalPerGyr = epsilon * (1 - returned + eta);
const productionPerGyrPerGasMass = yieldO * epsilon * (1 - returned);
const initialOxygenMassFraction = 0.005;
const inflowMassPerGyr = 0.08;
const histories = [
  { id: 'A', initialGasMass: 1, inflowMassPerGyr },
  { id: 'B', initialGasMass: 2, inflowMassPerGyr },
  { id: 'C', initialGasMass: 1, inflowMassPerGyr: 0 },
];

function exactState(history, timeGyr) {
  const { initialGasMass: gas0, inflowMassPerGyr: inflow } = history;
  const oxygen0 = initialOxygenMassFraction * gas0;
  const decay = Math.exp(-removalPerGyr * timeGyr);
  const equilibriumGasMass = inflow / removalPerGyr;
  const gasMass = equilibriumGasMass + (gas0 - equilibriumGasMass) * decay;
  const originalOxygen = oxygen0 * decay;
  const producedOxygen = productionPerGyrPerGasMass * (
    equilibriumGasMass * (1 - decay) / removalPerGyr +
    (gas0 - equilibriumGasMass) * timeGyr * decay
  );
  const inflowOxygen = inflowZ * inflow * (1 - decay) / removalPerGyr;
  const oxygenMass = originalOxygen + producedOxygen + inflowOxygen;
  return {
    timeGyr,
    gasMass,
    oxygenMass,
    oxygenMassFraction: oxygenMass / gasMass,
    originalOxygen,
    producedOxygen,
    inflowOxygen,
  };
}

function integratedGas(history, timeGyr) {
  const gas0 = history.initialGasMass;
  const inflow = history.inflowMassPerGyr;
  const decay = Math.exp(-removalPerGyr * timeGyr);
  const equilibriumGasMass = inflow / removalPerGyr;
  return equilibriumGasMass * timeGyr +
    (gas0 - equilibriumGasMass) * (1 - decay) / removalPerGyr;
}

function integratedOxygen(history, timeGyr) {
  const gas0 = history.initialGasMass;
  const inflow = history.inflowMassPerGyr;
  const oxygen0 = initialOxygenMassFraction * gas0;
  const c = removalPerGyr;
  const decay = Math.exp(-c * timeGyr);
  const equilibriumGasMass = inflow / c;
  const originalIntegral = oxygen0 * (1 - decay) / c;
  const productionIntegral = productionPerGyrPerGasMass * (
    equilibriumGasMass * (timeGyr - (1 - decay) / c) / c +
    (gas0 - equilibriumGasMass) * (1 - (1 + c * timeGyr) * decay) / (c * c)
  );
  const inflowIntegral = inflowZ * inflow * (timeGyr - (1 - decay) / c) / c;
  return originalIntegral + productionIntegral + inflowIntegral;
}

function midpointState(history, timeGyr, bins = 16_384) {
  let gas = history.initialGasMass;
  let oxygen = initialOxygenMassFraction * gas;
  const dt = timeGyr / bins;
  const inflow = history.inflowMassPerGyr;
  for (let bin = 0; bin < bins; bin++) {
    const gasRate = inflow - removalPerGyr * gas;
    const oxygenRate = productionPerGyrPerGasMass * gas + inflowZ * inflow - removalPerGyr * oxygen;
    const gasMid = gas + 0.5 * dt * gasRate;
    const oxygenMid = oxygen + 0.5 * dt * oxygenRate;
    gas += dt * (inflow - removalPerGyr * gasMid);
    oxygen += dt * (productionPerGyrPerGasMass * gasMid + inflowZ * inflow - removalPerGyr * oxygenMid);
  }
  return { gasMass: gas, oxygenMass: oxygen };
}

function balanceResiduals(history, timeGyr) {
  const state = exactState(history, timeGyr);
  const gasIntegral = integratedGas(history, timeGyr);
  const oxygenIntegral = integratedOxygen(history, timeGyr);
  const lockedStars = epsilon * (1 - returned) * gasIntegral;
  const outflow = eta * epsilon * gasIntegral;
  const oxygenProduced = yieldO * lockedStars;
  const oxygenInflow = inflowZ * history.inflowMassPerGyr * timeGyr;
  const gasResidual = state.gasMass + lockedStars + outflow -
    (history.initialGasMass + history.inflowMassPerGyr * timeGyr);
  const oxygenResidual = state.oxygenMass + removalPerGyr * oxygenIntegral -
    (initialOxygenMassFraction * history.initialGasMass + oxygenProduced + oxygenInflow);
  return { gasResidual, oxygenResidual, lockedStars, outflow, oxygenProduced, oxygenInflow };
}

const finalStates = Object.fromEntries(histories.map(history => [
  history.id,
  { initial: exactState(history, 0), final: exactState(history, horizonGyr),
    balance: balanceResiduals(history, horizonGyr),
    midpoint: midpointState(history, horizonGyr) },
]));

for (const history of histories) {
  const result = finalStates[history.id];
  assert.equal(result.initial.gasMass, history.initialGasMass,
    `${history.id}: zero-time gas identity`);
  assert.equal(result.initial.oxygenMass, initialOxygenMassFraction * history.initialGasMass,
    `${history.id}: zero-time oxygen identity`);
  assert.equal(result.initial.oxygenMassFraction, initialOxygenMassFraction,
    `${history.id}: equal initial O/H proxy`);
  assert.ok(Math.abs(result.balance.gasResidual) < 1e-12,
    `${history.id}: gas conservation`);
  assert.ok(Math.abs(result.balance.oxygenResidual) < 1e-12,
    `${history.id}: oxygen conservation`);
  assert.ok(Math.abs(result.midpoint.gasMass - result.final.gasMass) < 1e-8,
    `${history.id}: midpoint gas integration agrees with analytic result`);
  assert.ok(Math.abs(result.midpoint.oxygenMass - result.final.oxygenMass) < 1e-8,
    `${history.id}: midpoint oxygen integration agrees with analytic result`);
  assert.ok(Math.abs(result.final.oxygenMass - result.final.originalOxygen -
    result.final.producedOxygen - result.final.inflowOxygen) < 1e-14,
  `${history.id}: oxygen-origin components sum to total`);
}

// Histories A and B have equal observed initial O/H and the same absolute
// inflow, but different gas masses. A direct gas-mass measurement separates
// their initial oxygen inventories and their standard-chemistry forecasts.
assert.notEqual(histories[0].initialGasMass, histories[1].initialGasMass);
assert.ok(Math.abs(finalStates.A.final.oxygenMassFraction -
  finalStates.B.final.oxygenMassFraction) > 1e-4);
assert.ok(Math.abs(finalStates.A.initial.oxygenMass * 2 - finalStates.B.initial.oxygenMass) < 1e-15);

// History C has the same initial gas mass and O/H as A, but a different inflow.
// Measuring gas mass alone therefore leaves the source-history ambiguity.
assert.equal(histories[0].initialGasMass, histories[2].initialGasMass);
assert.ok(Math.abs(finalStates.A.final.oxygenMassFraction -
  finalStates.C.final.oxygenMassFraction) > 1e-4);

const output = {
  schema: 'asap-gas-regulator-nowcast/1',
  mode: 'synthetic analytical identifiability fixture',
  scope: 'fixed standard gas-regulator chemistry; no observational data or empirical descendant claim',
  abundance: 'oxygen mass fraction, proportional to linear O/H at fixed hydrogen fraction',
  units: { gasMass: 'arbitrary gas-mass units', oxygenMass: 'same mass units', time: 'Gyr' },
  parameters,
  derivedRates: { removalPerGyr, oxygenProductionPerGyrPerGasMass: productionPerGyrPerGasMass },
  histories: histories.map(history => ({
    ...history,
    initialOxygenMass: initialOxygenMassFraction * history.initialGasMass,
    initialOxygenMassFraction,
    forecast: finalStates[history.id],
  })),
  comparisons: {
    equalOxygenAbundanceDifferentGasMass: {
      histories: ['A', 'B'],
      gasMassMeasurementSeparatesInitialInventories: true,
      initialOxygenInventoryRatio: finalStates.B.initial.oxygenMass / finalStates.A.initial.oxygenMass,
      forecastOxygenMassFractionDifference: finalStates.B.final.oxygenMassFraction -
        finalStates.A.final.oxygenMassFraction,
    },
    equalOxygenAbundanceAndGasMassDifferentInflow: {
      histories: ['A', 'C'],
      gasMassMeasurementAloneSeparatesHistories: false,
      forecastOxygenMassFractionDifference: finalStates.A.final.oxygenMassFraction -
        finalStates.C.final.oxygenMassFraction,
      remainingRequirement: 'independent inflow history or a joint source/sink constraint',
    },
  },
  bookkeeping: 'gas: dG/dt=I−[(1−R)+η]εG; oxygen: dM_O/dt=y_O(1−R)εG+Z_in I−[(1−R)+η]εM_O',
  checks: {
    zeroElapsedIdentity: true,
    midpointBins: 16_384,
    maximumAbsoluteGasBalanceResidual: Math.max(...histories.map(h => Math.abs(finalStates[h.id].balance.gasResidual))),
    maximumAbsoluteOxygenBalanceResidual: Math.max(...histories.map(h => Math.abs(finalStates[h.id].balance.oxygenResidual))),
    midpointAnalyticTolerance: 1e-8,
    allPassed: true,
  },
  interpretation: 'A gas-mass measurement breaks the paired inventory ambiguity in A/B. It does not generally identify future O/H: A/C share gas mass and initial O/H but differ in inflow. The fixture fixes chemistry and inflow within each history; real source/sink, yield, calibration, phase and descendant uncertainties remain.',
};

console.log(JSON.stringify(output, null, 2));
