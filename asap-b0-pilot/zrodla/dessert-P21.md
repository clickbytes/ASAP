# P21 report: the witness matrix, and which next step separates the hypotheses most

Plan frozen at `664e7c6bdb05` and committed (18ef622) before the run; CPU float64, 16 processes, 23 minutes. Both gates pass (oracle minus entropy −0.0006 bits; an uninformative action −5 × 10⁻¹⁰ bits). Every EIG agrees between two seeds within 0.01 bits (criterion 0.03). Numbers are [computed] from `output.txt`; they are conditional on the priors and future errors fixed in the plan, which are scenarios. (`results.json` names commit 466a6f6 as the code commit: P22's plan was committed while this run was in progress; it touched no file of P21.)

## 1. Today's posterior (data: the Monte Carlo mass, the cross-section pole mass of PDG 2024, |sin θ|, T)

| hypothesis | prior | posterior | Bayes factor against H0 |
|---|---|---|---|
| H0 nothing missing | 0.25 | 0.065 | 0 |
| H2 biased Monte Carlo read-out | 0.25 | 0.160 | +1.30 bits |
| H3 gravity, ξ ~ 10⁸ | 0.25 | 0.387 | +2.58 bits |
| H1 (five members, 0.05 each) | 0.25 | 0.077 to 0.079 each, 0.389 together | +2.56 to +2.61 bits |

Entropy of the label today: 2.64 bits. Every hypothesis that supplies D earns the same 2.6 bits: **on today's data the residents and gravity cannot be told apart**. That is the rank-one statement of the brief, now in numbers. The 2.6 bits are below the 6.7 of P7's row A by P22's measure because this study carries E1's full budget on the critical mass (0.48 GeV, including 0.3 GeV non-perturbative) and the 0.5 GeV interpretation term on the Monte Carlo mass.

## 2. The witness matrix (today-weighted median, 16 to 84 %)

| hypothesis | pole mass | D | its own witness |
|---|---|---|---|
| H0 | 171.8 [171, 172] | 0 | none |
| H2 | 171.4 [171, 172] | 0 | none (the Monte Carlo mass sits above the pole mass) |
| H3, H1-L | 172.5 [172, 173] | 0.010 [0.006, 0.014] | none |
| H1-S | the same | the same | \|sin θ\| 6 × 10⁻⁶ [10⁻⁸, 0.002] |
| H1-X | the same | the same | T 2 × 10⁻⁹ [10⁻¹⁴, 3.5 × 10⁻⁴] |
| H1-X1 | the same | the same | T −1 × 10⁻⁹ [−1.1 × 10⁻⁴, −10⁻¹⁴] |
| H1-SM | the same | the same | r 0.007 [0.005, 0.009]; an axion with probability 0.8 |

With the mass of a class T resident log-uniform up to the instability scale, its median sits at 10⁷ GeV, where its witness is invisible: **the Higgs couplings and the W mass are not witnesses for a typical resident**, only for one below about 10 TeV.

## 3. Expected information of each next step

| action | cost | EIG (bits) | E[posterior of the truth] |
|---|---|---|---|
| B2 threshold scan + α_s to 0.0001 | decades | 0.57 | 0.34 |
| B threshold scan | decades | 0.47 | 0.32 |
| F r to ± 0.001 | years | 0.39 | 0.30 |
| **A read 2603.28865 (pole ± 0.26)** | **hours** | **0.38** | 0.30 |
| G another cross-section pole mass ± 0.4 | years | 0.30 | 0.28 |
| E haloscopes over 50 to 200 µeV | years | 0.27 | 0.28 |
| C2 T to ± 0.002 | decades | 0.03 | 0.22 |
| C1 T to ± 0.02 | years | 0.002 | 0.21 |
| D2, D1 \|sin θ\| to ± 0.02, ± 0.05 | decades, years | ≤ 0.001 | 0.21 |

## 4. Decision (plan, section 7)

- **The affordable step with the most information is A**, reading the cross-section pole mass in full: it costs hours and gives 0.38 bits, within 0.01 bit of the best measurement of the coming years (r). It was done as P22.
- No single step, even the threshold scan, gives more than 0.6 bits about the label: the top mass separates "something supplies D" from "nothing does", and nothing in reach separates the suppliers except SMASH's r and axion. **The programme's own work after A must create new meters** (plan, section 7): the gauge meter (P13), gravitational-wave witnesses, and the test of whether a condition beyond λ = 0 exists at all (space A, P23).
- The precision electroweak and Higgs-coupling programmes, as modelled here, are worth almost nothing for this question (≤ 0.03 bits), because a resident that fills D is most likely far above their reach.

## 5. What this does not show

Which hypothesis is true; the numbers move with the priors (equal across classes, log-uniform masses) and with the future errors chosen. Correlations between data are ignored. The jump is scaled linearly with D. Class L and H3 have no witness here because none is computed yet, not because none exists.
