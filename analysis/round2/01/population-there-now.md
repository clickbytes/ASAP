# What population exists there now? A conditional numerical envelope

2026-12-28 · Synthetic forward population example, no real abundance access or new empirical prediction. This extends [the inverse-time analysis](../../../docs/INVERSE-TIME.md) and [the historical mixed-age daughter work](../../lead-mixed-age-bounds.py); unlike those inverse calculations, it propagates a specified population from emission to a later epoch. It cannot observe the remote region now.

## Authoritative constants and explicit state

The [IAEA RGU-1 reference-material sheet](https://nucleus.iaea.org/sites/AnalyticalReferenceMaterials/Shared%20Documents/ReferenceMaterials/Radionuclides/IAEA-RGU-1/RS_IAEA-RGU-1.pdf), read at the half-life/uncertainty entries, tabulates 238U half-life 4.468(5)×10^9 years and 235U 7.04(1)×10^8 years. This is a dated authoritative public anchor, not a claim of the latest universal evaluation. A [published IUPAC-IUGS evaluation](https://www.sciencedirect.com/science/article/pii/S0016703715005931), read at its abstract/evaluation excerpt, discusses systematic uncertainty in uranium constants. The following sensitivity corners preserve the IAEA quoted magnitudes without promoting them to a new confidence interval.

Both uranium parents primarily alpha decay; this example fixes their ordinary laboratory-rate approximation. It does not import the large charge-state effect of bound-state beta decay in bare Re-187. Ionization, stellar burning, neutron capture and transport would require an additional rate/network model. Daughter Pb is not modeled as an instantaneous one-step uranium product: full chain timing and daughter retention would be separate assumptions.

## Synthetic population and interval

At emission set N238=1 and N235=0.1 in units of initial 238U number. The dimensionless ratio 0.1 is deliberately synthetic, not a measured astronomical or terrestrial composition. Stipulate a later interval **Delta tau=5 Gyr of local proper time**. No redshift was assigned or cosmological integral evaluated. Interpreting a redshift-derived lookback as this proper interval would additionally require a cosmology and a comoving/history approximation; emission epoch t_U, local elapsed tau and nuclear preparation age remain distinct.

For each parent, `dN_i/dtau=P_i(tau)−lambda_i N_i`, hence

`N_i(T)=N_i(0) exp(−lambda_i T)+integral_0^T P_i(s) exp[−lambda_i(T−s)] ds`.

All N values and production integrals here are normalized to initial N238. Production has units initial-N238 per Gyr. A closed cohort has P=0. A constant source has `P235=0.1 P238`, preserving a stipulated production yield ratio while changing the age distribution.

| Source P238 | Later N238 | Later N235 | Later 235U/238U |
|---:|---:|---:|---:|
| 0 | 0.460391 | 0.000727785 | 0.00158080 |
| 0.05 | 0.634306 | 0.00576911 | 0.00909516 |
| 0.10 | 0.808221 | 0.0108104 | 0.0133756 |
| 0.20 | 1.15605 | 0.0208931 | 0.0180728 |

Thus the same synthetic emission population and elapsed interval admit very different later populations when source history changes. These source values are sensitivity fixtures, not a measured r-process rate or calibrated astrophysical prior. They show why decay permission/rate alone does not determine population abundance.

## Computable bound allowing arbitrary production timing

**R2-01-N01.** Suppose production is nonnegative, every injected parcel has the same 235/238 ratio 0.1, and its total injected 238U is at most Q=1 initial-N238. No removal or extra reaction is allowed. Then after 5 Gyr:

`0.00158080 <= N235/N238 <= 0.0689732`.

The lower endpoint is the original cohort's ratio: no parcel born later can have a lower surviving 235/238 ratio under these fixed rates. The upper endpoint is all allowed production injected at the final instant, `(0.1 exp(−lambda235 T)+0.1 Q)/(exp(−lambda238 T)+Q)`. For these constants, bounding the source integral follows by maximizing `exp(−lambda235 u)−(Rmax/0.1)exp(−lambda238 u)` on u∈[0,T]; its only possible interior stationary point is a minimum, so the endpoint bound suffices. The last-instant pulse is an envelope, not a realistic instantaneous enrichment event. Smooth histories can approach it. Without a total-source bound or yield restriction the narrower interval is unavailable; transport/removal can destroy it entirely.

Status: derived conditional envelope; units: dimensionless ratios, stipulated proper Gyr and normalized injected counts. A mathematically correct allowed source history outside this interval falsifies the bound. A real ratio outside it would reject at least one initial-state/source/rate/transport assumption; it would not uniquely imply changed decay laws. Changing the yield distribution after seeing an outcome would be a different model.

The IAEA half-life uncertainty corners give a closed-cohort ratio range 0.00156841–0.00159326. This deterministic parameter sensitivity is much narrower than the stipulated production-timing envelope. It is not a full uncertainty budget: initial ratio, source total/yields, elapsed proper time, mixing and environmental reaction history are not measured here.

## Reproduction and limits

The [script](now_population.py) emits [the synthetic record](now-population.json). It tests zero elapsed time, zero decay rate, zero production, monotonic constant-source response, and pulse histories at six injection times against the derived envelope. It uses no abundance catalogue, observational age or redshift. `python -B analysis/round2/01/now_population.py` took 0.080 s wall time with the existing build-drive TEMP/TMP environment; the JSON is a research record, not an external dataset export.

To answer the actual remote-population question, constrain production, removal and mixing over the unobserved interval and propagate their distributions alongside a physically justified proper-time mapping. Even a measured isotope ratio at emission cannot establish that the region is closed. The meaningful output is a conditional population envelope, not a reconstruction of what must exist there now. No H0–H6 status changed.
