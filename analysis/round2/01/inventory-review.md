# Independent mathematical review of P-0135

2026-12-28 · Reviewed [P-0135](../../../protocols/P-0135.md), identified by the coordinator as commit `0295516`, and the current [inventory implementation](../inventory.py) and [saved output](../inventory.json). No lead files changed. This is independent derivation/software review of the same synthetic assumptions, not independent observations or validation of a conserved astronomical tracer.

## Convex endpoints: no defect found

Let y=exp(−lambda_s T), p=lambda_f/lambda_s>1, and let dQ be the added slow-parent inventory at birth, normalized to the initial slow inventory. Each parcel contributes z dQ to current slow inventory and z^p dQ to fast inventory divided by the fixed initial/injected fast-to-slow yield ratio, where y<=z<=1 and total Q<=1. At measured normalized slow inventory S, added surviving slow inventory is u=S−y.

For fixed Q>0, Jensen gives `integral z^p dQ >= u^p/Q^(p−1)`. To minimize this expression take the largest allowed Q, namely min(1,u/y), giving `u*max(y,u)^(p−1)`. If u<y, inject Q=u/y at the earliest allowed time z=y. If u>=y, inject Q=1 at z=u; u<=1 is necessary. For the upper endpoint z^p<=z, so the fast contribution is at most u, achieved by Q=u at z=1. Add the original fast survival y^p to both. This independently reproduces the lead envelope and its feasibility restriction 0<=u<=1.

For any intermediate fast inventory, mix the two endpoint source measures. Both contribute the same u. Their convex mixture remains within Q<=1 and has support only at z=max(y,u) and z=1. Thus the claimed two-pulse realizability is valid. These z values correspond to physical parcel ages −log(z)/lambda_s within [0,T] for finite T. A zero surviving added inventory needs no source; coincident endpoints need one pulse. The y=0 case is only a limiting infinite-duration representation, not an actual finite birth time.

## Disconnected branches: alternative numerical witnesses

The [independent checker](review_inventory.py) does **not** import the lead implementation. It constructs 4,097 injection ages directly in proper Gyr and solves simultaneous slow/fast inventory equalities with nonnegative source masses and total mass<=1. The [saved witnesses](inventory-review.json) validate these selected interior cases:

| S | Duration, Gyr | Independent LP |
|---:|---:|---|
| 0.8 | 20 | Feasible |
| 1.15 | 0.3 | Feasible |
| 1.15 | 1 | Infeasible |
| 1.15 | 10 | Feasible |
| 1.15 | 12 | Infeasible |
| 1.7 | 0.4 | Feasible |
| 1.7 | 4 | Infeasible |

For S=1.15 at T=0.3, a distinct two-pulse witness injects approximately 0.105926 at the present endpoint and 0.093814 at parcel age 0.3 Gyr. At T=10, another witness injects approximately 0.919938 at age zero and 0.074887 at age 9.152832 Gyr. Each uses total source below one and reproduces both inventories to displayed numerical precision. These validate the existence of separated young/old feasible regions. They do not independently certify every decimal digit of the lead's continuous root boundaries.

The selected infeasible cases remain infeasible on the finite grid; that alone cannot prove continuous infeasibility. The convex inequalities above supply the continuous criterion independently. Conversely, every numerical feasible witness is a valid allowed discrete history up to solver tolerance. The S=0.8 solution happens to use three grid pulses; it is an alternative witness, not a contradiction of existence of a two-pulse continuous construction. The original population is fixed and is not counted against the added-source cap.

**R2-01-R01.** No mathematical or numerical defect was found in the moment envelope or two-pulse construction under the protocol's assumptions. The S=1.15 disconnected branches must be retained: a stable-inventory value does not generically select a unique age or even one connected age interval. S=0.8 remains unbounded above in this model; this is absence of an internal upper bound, not a physically permissible claim of arbitrarily old cosmic matter.

## Stable reference and uncertainty limits

The extra observable S requires a conserved reference, no replenishment of that reference, an initial slow/reference calibration and a common material accounting volume. Being a stable nuclide establishes none of those transport or source assumptions. An uncalibrated initial reference adds a scale nuisance; replenishment, selective escape, dust depletion or unequal mixing can undo the restriction. Shared-denominator measurement covariance and production-yield uncertainty must enter a real joint likelihood. A star's stable-element abundance is not automatically this conserved inventory reference.

The protocol openly labels chosen synthetic inputs and prior hand reasoning. No observed stable-reference measurement or evidence of improved empirical identification has been supplied. Review falsifier: any nonnegative allowed source measure outside the convex envelope, or an endpoint without an allowed source construction. None was found. New physical source flexibility must be recorded as a model change, not silently absorbed into the present conclusion.

Execution: `python -B analysis/round2/01/review_inventory.py` took 0.135 s internal runtime with TEMP/TMP from the `round2-01` build job. Seven feasibility assertions passed; all displayed feasible witnesses had zero inventory residual at reported floating-point precision. This is a separate implementation and analytical pass, with common constants and synthetic targets. It is not a new astronomical score.
