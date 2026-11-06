# Numerical methods and evidence scope

## Inputs and uniform certificates

The finite two-group layered absorbing model has left/right propagation and a terminal detector. The full certificate uses eight independent entries in a closed radius-0.001 box around G0=((0.6,0.15),(0.05,0.45)) and G1=G0/2. Response examples use exact terminating-decimal matrices G0=((0.6007,0.1493),(0.0504,0.4494)) and G1=((0.2992,0.0756),(0.0245,0.2258)). Scientific input definitions are stored with their datasets.

dptr.material contains inverse/transfer operations, explicit spectral projections, second exterior powers and interval bounds. dptr.material_box exports 20 core quantities and 153 domain/sign/threshold comparisons, including 18 conservative threshold cells. Each comparison retains relation, threshold, strictness and supporting records. A zero strict margin is not a pass. The full-depth consequences additionally require the analytical localization and monotonicity arguments; no finite enumeration proves those arguments.

The accuracy grid retains all 4,818 points, including invalid budgets and failed sufficient conditions. certificates.jsonl stores complete per-point certificates and native endpoints; precision_grid.csv is the rectangular projection; certificates.json holds aggregate and representative-window records. There are 1,043 conservative uniform passes. Failure of a sufficient condition is not impossibility of response estimation.

## Response solver and coverage

Layerwise block elimination uses F0=0, Fi=(I-Ci F(i-1))^-1 Ci and hi=Fi h(i+1), with Ci half the actual layer material. Positive binary rescaling and logarithmic accumulation prevent underflow. Reduced determinants and interval divisors are checked. Precision starts at 60 digits and can escalate to 120/240 for the declared width target; all released profiles completed at 60 digits.

The L=96 and L=192 layouts enumerate all profiles within their budgets (42 and 163). L=512 has one baseline and 12 selected/sample profiles at each weight 1,3,9. Actual addresses and end-biased, spaced or seeded-random selection labels are retained. Integer seeds are scientific inputs, not version labels. Sample extrema must not be treated as exhaustive extrema.

For eta=log(p_x)-log(p_0)-w log(r), the numerical uncertainty includes the factor w on the log(r) uncertainty. Baseline identities at w=0 are exact. The actual optimum common representative, envelope center, specified public representative and certified bound are distinct quantities.

## Postprocessing and figures

Center calculations use an independent 100-digit interval context and retain the uncertainty of their saved response inputs. Extrema use [min lower,min upper] and [max lower,max upper], never midpoint ranking. The two center CSVs preserve five summaries, 163 individual rows, extrema candidates and outward bounds supporting display columns. Figure exports read explicitly selected response/grid directories. Plotting midpoint fields do not replace interval certificates. Final author-prepared Origin layout is outside the numerical reproduction claim.

## Short-gap evidence

The pair task solves both full L=64 systems by exact rational block elimination and checks all 256 internal original equations. Exact source fractions lie within the independently calculated interval responses. Strict separation uses integer cross multiplication for 98 p_B > 102 p_A.

The full family enumerates every pair 2 <= i < j <= 63 exactly once. Its neutral input defines materials, source/boundaries, 2% threshold, precision, enumeration and all 61 by 31 constraints. Every response is recomputed before creating the new chain, which binds the neutral input, current solver source and preceding record. A chain is an integrity mechanism, not a proof of numerical correctness.

For each nonempty subset, response endpoint enclosures yield the optimum relative-error interval and representative 2ab/(a+b), using exact endpoint fractions. Overlapping extrema retain all candidates. Empty subsets are NA and singleton optimum errors are exactly zero. summary_table.json is a selected summary; all_subfamilies.csv and family_summary.json retain every prescribed subset. extrema_candidates.json retains candidate extrema. These thresholds refer only to the specified fixed material point and finite nested families.

## Exact finite-chain identities

dptr.algebra uses Fraction-based Gaussian elimination to calculate h*=(I-P)^-1 d, R h*, B^-1 u and the clock of the exact success-conditioned kernel Q* independently. The final detector transition counts as one step. Four simple chains and twelve two-group cases (lengths 2,3,4,8; unit, donor and exact reference gauges) test identities and shortest successful distances. Exact rational inputs are retained. The reference two-group inputs are outside the spectral material box; these consistency checks are not a certified adjoint implementation or a proof of asymptotic bounds. Q* differs from the approximate-adjoint sampling kernel Q.

## Data encodings and provenance

- Exact rationals are numerator/denominator objects or canonical fraction strings. Parameters, seeds and enumeration sets remain exact.
- Native dyadics encode (-1)^sign * mantissa * 2^exponent and a mantissa bit count. Both native endpoints are kept independently of decimal representations.
- Outward decimal bounds enclose native endpoints. Rounded display strings are for presentation and are not standalone certificates.
- run_metadata.json records actual calculation versus pure postprocessing, source/input/output hashes, runtime precision information in task records and completion status. Short-gap provenance and chain files bind the exact scientific input and solver separately.
- Read-only checks never replace evidence. Recalculation requires a new directory. Differences in timing, timestamps or source hashes are not scientific discrepancies; scientific comparisons use exact fractions, interval validity/containment, strict thresholds and complete coverage.

No material-recovery circuit, general quantum linear solver, complete certified adjoint evaluator or joint finite-precision sampling/weight/truncation implementation is included. Uniform-state/local-support statements in the associated study are analytical, not new numerical experiments here. Material-query conclusions do not imply end-to-end quantum speed advantage.

## Method sources

These references identify mathematical tools; they do not license the original code.

1. S. M. Rump, Verification methods: Rigorous results using floating-point arithmetic. Acta Numerica 19, 287–449 (2010).
2. R. E. Moore, R. B. Kearfott, M. J. Cloud, Introduction to Interval Analysis. SIAM (2009), DOI: 10.1137/1.9780898717716.
3. E. Bar-Shalom, O. Dalin, M. Margaliot, Compound matrices in systems and control theory: a tutorial. Mathematics of Control, Signals, and Systems 35, 467–521 (2023).
4. T. Kato, Perturbation Theory for Linear Operators. Springer (1995).
5. E. Milliken, Applications of the fundamental matrix to mean absorption and conditional mean absorption problems. Statistics & Probability Letters 151, 106–115 (2019).

mpmath 1.3.0 is an external dependency. Its third-party terms are reproduced in NOTICE.txt. The arithmetic library is not claimed to be formally verified.
