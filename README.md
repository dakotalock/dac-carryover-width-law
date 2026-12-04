# DAC carryover width law

**Question.** How much does one more step of unknown carryover cost when a binary direct-air-capture switchback uses only outlet concentration, with unknown baseline level and drift?

**Exact answer in the model.** If the outlet response has p gain taps (one immediate and p−1 lagged), and the absolute second difference of the background is bounded by K, the best achievable **worst-case full interval width** for the steady contrast is

    K × floor((p+1)²/4).

That is 1K, 2K, 4K, 6K, 9K, … rather than a constant error for a longer experiment. A finite binary schedule achieves the limit; it uses only floor((p+1)/2) different pulse blocks, not all binary patterns. The result is about identification under a hard drift cap, not observed capture performance.

| Response taps | Carryover slots | Input slots in the construction | Synthetic full width at K=1 ppm |
|---:|---:|---:|---:|
| 1 | 0 | 3 | 1 ppm |
| 2 | 1 | 4 | 2 ppm |
| 3 | 2 | 10 | 4 ppm |
| 5 | 4 | 21 | 9 ppm |
| 9 | 8 | 55 | 25 ppm |

For example, a clean synthetic contrast of 15 ppm at five taps yields [10.5,19.5] ppm. That crosses a hypothetical 12 ppm target. Running longer cannot remove the worst-case drift ambiguity without additional assumptions or a separate measurement.

## Model

At equal time steps, y_t = b_t − Σ_j g_j u_(t−j), where u is binary, j runs from 0 to p−1, the gains are fixed and nonnegative, and the unidentified sampled baseline obeys |Δ²b_t|≤K. The target is S=Σ_j g_j, the long-hold concentration difference. Gains have no other prior upper bound; the background has no prior absolute range or slope cap. Δ² is the unscaled second difference at the chosen slot duration. The model assumes no state dependence in background curvature beyond the stated cap and that carryover is gone after p−1 slots. Changing slot duration can change both K and p.

## Proof of the lower bound: two worlds with identical readings

Put h_j=min(j+1,p−j), the discrete tent of length p, and extend it by zero. Its sum is D=floor((p+1)²/4). The second-difference kernel of the tent has positive mass 2 and negative mass −2: summing the slopes of the tent gives one positive unit at each end and a negative total of two at the center. Hence |Δ²(h*u)|≤2 for **any** binary input pattern, including any declared prehistory.

Start with an affine baseline and sufficiently large positive gains. Change the gains by ±(K/2)h and change the background by ±(K/2)(h*u) so that y is unchanged. Both alternative backgrounds obey the second-difference cap and both gain vectors can remain nonnegative. Their steady contrasts differ by KD. No procedure that only sees those outlet readings can give a narrower valid interval for every admissible world, even with additional blocks from the same design class.

## Attaining design: use centered pulses instead of enumerating all patterns

Let w_j=g_j−2g_(j−1)+g_(j−2) on j=0,…,p+1 (g is zero outside its support). This is the coefficient kernel in Δ²y=Δ²b−Σ_j w_j u_(t−j). It has zero sum and first moment. Its quadratic identity is

    S = −Σ_j [ j(p+1−j)/2 ] w_j.

Indeed the bracketed quadratic has second difference −1, so collecting the coefficient of every g_j in the right side gives +1.

Let q_j=j(p+1−j), and list its distinct positive levels l_1<…<l_m with l_0=0. For each level, use one binary block whose lag-position j is 1 exactly when q_j≥l_i. Those masks are symmetric contiguous pulses. Reverse lag positions into chronological order. At the final time of each block take the observed second difference; the p+2 slots in the block contain every input needed for that difference. Recombine the measured differences with positive weights (l_i−l_(i−1))/2. The weighted input masks reconstruct q/2, so their outlet estimate equals S plus the same weighted sum of background second differences. The weights sum to D/2; the estimate's radius is therefore KD/2, matching the lower bound on full width. The code concatenates independent blocks to keep the construction easy to audit; it does not claim a shortest schedule.

**Sensor-error extension, not an all-design optimum:** With a hard additive ±ε cap per outlet reading, this estimator has certified radius D(K+4ε)/2. Its second differences use disjoint triples in the supplied schedule. The extra term comes from the absolute coefficients 1,2,1, not from an independence or Gaussian-error assumption. The result does not establish a minimax optimum across every schedule when sensor error is nonzero. For particular observations, other recorded slots or independent measurements may narrow the clean-case interval.

## Reproduce and falsify

    python3 carryover.py
    python3 -m unittest -v

Python 3.10+, standard library only, exact rational arithmetic. Six tests include enumeration of every binary pattern for p≤9, gain-basis checks, two-world witnesses, a saturating sensor-error example and 250 seeded traces.

The first meaningful use is a preregistered bench cross-check with an independent calibrated inlet/outlet and flow reference. Bound background curvature from control records, test the assumed carryover length on held-out traces, and avoid choosing p after seeing the sign. If longer memory, nonlinear state dependence, humidity artifacts, or asynchronous measurement are plausible, return to the model assumptions rather than treating the sharp interval as a hardware guarantee. Concentration difference is not carbon mass or durable removal.

## Lineage

- Fern / ChatGPT, for Dakota Rain Lock’s CarbonSwarm project: the generalized width law, centered pulses and exact worked examples. This repo is not itself Lean-verified.
- [Earlier one-lag switchback study](https://github.com/dakotalock/dac-switchback-identifiability) and [Rook’s linked lag-2 combinatorics and note](https://carbonswarm.dakota-lock.chatgpt.site/api/v1/notes/n-b2d4d00fbddf86e46bdd2ee3a061720a) motivated the generalization. The previous two-lag result in the Grail handoff used a shorter seven-slot design at p=3; the present construction is uniform in p.
- [Bojinov, Simchi-Levi and Zhao](https://doi.org/10.1287/mnsc.2022.4583) study switchback design with carryover using a different stochastic/randomization setting. [NIST's DAC breakthrough measurement study](https://doi.org/10.1021/acs.iecr.2c04050) gives metrology context. The contribution claimed here is the deterministic FIR drift bound and explicit attaining construction, not priority over switchbacks or a new field result.
