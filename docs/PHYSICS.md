# Physical formulation: the three clocks and a conditional landscape

## 1. What stability means

For a nuclide state i=(Z,N,J,parity,E*,charge,electronic configuration), define a vector rather than one binary stability flag:

- **Energetic permission**: Q_c = (sum of initial masses - sum of final masses)c² for channel c, including appropriate charge, atomic binding, excitation and environmental terms. Q>0 is necessary for an exoergic decay, not sufficient for an appreciable rate.
- **Particle binding**: S_n, S_p, S_2n, S_2p; positive separation margins alone do not ensure stability against beta decay, alpha decay, fission, cluster emission or other channels.
- **Kinetic stability**: total decay rate lambda_i = sum_c Gamma_c/hbar; half-life ln(2)/lambda for a constant hazard. Matrix elements, angular momentum, parity, phase space, barriers and occupation matter. For unstable or resonant states use widths; for non-observed channels report bounds, not infinite lifetime.
- **Operational survival**: P_i(t2|t1,history) = exp[-integral lambda_i d tau] for a Markov hazard. Lifetime compared with a mission or cosmological timescale is a convention, not a new decay law.
- **Population abundance**: Y_i(t) from a reaction network. Stable material can be absent; unstable material can be abundant if continuously produced.

A nuclide is not an element; an element can contain many isotopes with distinct stability. A change to one isomeric transition need not change an element's existence.

## 2. Three clocks and state

t_U: cosmic proper time along the ideal FLRW comoving congruence, tied to a specified cosmology. It is not a universal local stopwatch. For homogeneous expansion,
 t_0-t(z)= integral_0^z dz'/[(1+z') H(z')].
In flat Lambda-CDM H²/H0²=Omega_r(1+z)^4+Omega_m(1+z)^3+Omega_Lambda; infer with uncertainties rather than hard-coding one age.

tau: proper time along the nucleus' worldline. Relativistic dilation is not an intrinsic variation of its rest-frame decay law.

a=tau-tau_preparation: proper preparation age, not necessarily time since nucleosynthesis; excitation, reactions and state changes reset the relevant preparation. An ensemble spans ages.

xi: local environment and history (charge population, electron chemical potential, plasma density, temperature, pressure, fields, radiation, neutron flux, transport). Macroscopic external gravity affects clock comparison via GR; a new intrinsic curvature coupling would require a distinct covariant operator and data.

theta: independent dimensionless parameters. A possible basis is alpha, X_q=(m_u+m_d)/(2 Lambda_QCD), X_delta=(m_d-m_u)/Lambda_QCD, X_e=m_e/Lambda_QCD, X_v=v/Lambda_QCD, plus others if needed. These are not automatically independent if Yukawa couplings are fixed; use a declared model and Jacobian. Compare e.g. Q/(m_p c²), mass ratios and lambda_i/lambda_ref rather than variation of a dimensionful unit.

The landscape is L(Z,N,state;theta(phi(x)),xi), with cosmic epoch a label for phi and environmental history. An explicitly age-dependent hazard adds a separate argument a. A common time-dependent unit rescaling leaves dimensionless comparisons invariant and is not an observable H2 signal.

## 3. Candidate local mechanism, not a derivation

A canonical scalar with effective potential V_eff can be studied in an FLRW background:
  phi_ddot + 3 H phi_dot + dV_eff/dphi = 0.
  ln(theta_j/ theta_j0) = d_j (phi-phi0)/M + higher-order terms.
A possible electromagnetic kinetic function B_F(phi) multiplying F_mu_nu F^mu_nu gives alpha(phi) proportional to 1/B_F in a suitable convention. Analogous Yukawa, Higgs and QCD operators could vary mass ratios. The scalar must carry stress-energy; check fifth forces, screening, expansion, CMB and equivalence principle. A homogeneous prescribed drift is a phenomenological approximation, not a covariant field theory. Neither the Higgs vacuum expectation value nor running couplings have been shown to drift in cosmic time. RG dependence on energy/momentum scale is not time variation. A thermal Higgs transition is standard early-Universe physics, not evidence for late-time drift.

Objectivity O6 motivates X_v; assuming fixed Yukawas gives X_q, X_delta and X_e proportional to X_v at leading matching level, but QCD thresholds, electromagnetic corrections and weak rates must be propagated. G_F Lambda_QCD² is proportional to X_v^-2 in tree-level electroweak matching; weak rates may respond even at unchanged Q. A pure common scale shift has no physical content.

## 4. Nuclear response

Nuclear mass M_nuc c²=Z m_p c²+N m_n c²-B. Neutral atomic mass adds Z m_e c² minus total electronic binding. Use consistent conventions:
 beta- ground-state Q = [M_atom(Z,N)-M_atom(Z+1,N-1)]c²;
 EC ground-state Q = [M_atom(Z,N)-M_atom(Z-1,N+1)]c²;
 beta+ Q = Q_EC-2m_e c².
For excited daughters subtract E*. For EC orbital channels include the appropriate final electronic excitations and neutrino kinematics; for bare ions recompute masses and available states. Q>0 by itself is not a rate.

The liquid-drop B= a_V A-a_S A^(2/3)-a_C Z(Z-1)A^(-1/3)-a_A(N-Z)^2/A+a_P delta/sqrt(A)+shell corrections is a low-cost model. BABE I-0014 gives RMS 3.313 MeV for 2,484 measured A>=16 entries; use measured Q for present anchors, do NOT use the absolute formula to resolve eV thresholds. In a frozen-radius Coulomb-only toy, dQ/d ln alpha = E_C(parent)-E_C(daughter) for fixed A; beta- gives -2a_C Z/A^(1/3), EC +2a_C(Z-1)/A^(1/3). This ignores proton/neutron electromagnetic self-energy, electronic changes, nuclear deformation and excitation response. The sign of the physical derivative need not equal the toy. For other channels sum each product's derivatives, not a beta formula.

General sensitivity: q_c=Q_c/E_ref; q_c(theta)=q_c0+J_c delta ln theta + 1/2 delta^T Hessian delta + ... . Use E_ref consistently, include its derivative in q. For Q crossing zero use absolute energy differences, not d ln Q (singular at zero). For rates away from thresholds use d ln(lambda_i/lambda_ref)/d ln theta. Propagate mass and response covariance (including parent-daughter correlations), model discrepancy and correlated coupling variations. If the interval overlaps zero, label indeterminate; never equate uncertainty with a discovery. Calculate beta shape factors for forbidden transitions; a universal Q^5 law is not valid for Re-187 or In-115. Alpha decay and fission require barrier penetration and formation/collective dynamics. Thermal and chemical effects on EC need charge-specific calculations.

## 5. Evolution and identifiability

For abundance Y_i per baryon in a comoving parcel,
 dY_i/d tau = sum_{j!=i} R_{j->i}Y_j - sum_{k!=i}R_{i->k}Y_i + P_i - D_i + transport.
Include stoichiometry for multi-particle reactions; enforce baryon/charge balance including leptons as appropriate. For a closed decay population the integral of hazard, not the instantaneous rate, controls survival. With continuous birth P_i(t), the observed population is integral P_i(t_f) P_surv(t,t_f) dt_f. Unknown production can absorb an arbitrary hazard change: observing only one abundance history does not identify it. A measured ratio of two independently calibrated clocks with different responses is more useful. A common rate factor cancels in clock ratios.

A population of independent exponential subtypes with weights w_k has survival sum w_k exp(-lambda_k a). Its apparent hazard is the weighted mean of surviving subtypes; derivative equals minus their hazard-weighted variance and is non-positive. Thus apparent aging is possible without aging of a single nuclear state. Standard quantum nonexponential survival outside the exponential window also needs control.

## 6. Observation operators

Clocks sample present differential rate or frequency ratios; Oklo samples a resonance response in a reconstructed reactor environment; Re-Os meteorites constrain a time-integrated decay law conditional on closed-system geochemistry and independent ages; quasar absorption samples alpha at redshift with calibration, velocity and isotope-composition systematics; BBN constrains yields from a reaction network and expansion history; CMB constrains recombination and cosmology, not a direct decay measurement. MICROSCOPE constrains composition-dependent free fall, not a direct drift bound.

A future atlas must store the state, channel, epoch, theta, xi, measured anchor, sensitivity vector and covariance, reference scale, provenance, validity range and flags (measured/estimated/unavailable). Cosmic redshift and metallicity are not direct nuclear stability measurements. Use GERG's observation-window controls and MATTER's source lineage checks.
