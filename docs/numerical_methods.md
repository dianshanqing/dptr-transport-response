# Numerical methods

## Model and indexing

A particle starts in group 1 of layer 1. In a layer of material m, the entry G_m[a,b] gives the probability of surviving and entering group b from group a. One minus the row sum is the absorption probability. After survival, left and right steps are equally likely. Right escape in either group counts as detection. Left escape ends the history without detection.

For a fixed profile, G_i is the matrix at physical layer i, selected from the two materials G0 and G1. The entries of h_i give detection probabilities for the two initial groups. The boundary equations are

    h_0 = 0,   h_(L+1) = (1,1)^T
    h_i = G_i (h_(i-1) + h_(i+1)) / 2
    p = (h_1)_1.

Stacking the interior vectors gives `h* = (I - P)^(-1) d`, where P describes transitions among interior states and d gives the one-step detection probabilities. The source response is the first entry of `h*`. All responses refer to fixed material profiles.

Physical layers and the CSV columns `i` and `j` are one-based. The source pair [1,1] denotes layer 1 and group 1. In `arrangements.json`, `selected_slots` and `defect_sites` are zero-based, as are fields ending in `zero_based`. For example, in the 96-layer case slot 0 is site 13, or physical layer 14. The center tables also provide one-based site numbers.

The reference material matrices are G0 = ((0.60,0.15),(0.05,0.45)) and G1 = G0/2. The closed material box allows each of the eight entries to vary independently by up to 0.001. The fixed noncommuting pair is G0 = ((0.6007,0.1493),(0.0504,0.4494)) and G1 = ((0.2992,0.0756),(0.0245,0.2258)).

## Equal-count controls and the unequal-count example

The `transport-controls` task compares substitutions at A = {28,37} and B = {32,33} in a 64-layer medium. The three cases use the reference matrices, the perturbed G0 with G1 = G0/2, and the fixed noncommuting pair. The contribution from rightward steps alone is the first component of (G_1/2) ... (G_L/2) (1,1)^T. The full response sums all successful particle histories. Forward transfer and elimination from the right boundary give independent rational solutions for all eight full responses, including the unequal-count example below.

For proportional matrices G1 = c G0, let N count departures from substituted layers. The full response divided by the baseline response is the conditional expectation of c^N given detection in the baseline medium. A particle moving only to the right leaves each layer once. With return visits, the distribution of N depends on the spacing and the distances to the boundaries.

For positive responses a and b, the best common estimate is 2ab/(a+b). Its worst relative error is |a-b|/(a+b). The acceptable intervals are disjoint exactly when this error exceeds the tolerance. The 1,060-layer example uses 26 groups with offsets 0,1,9 from 20+40j for j = 0,...,25. In the first 19 groups, one profile uses offsets 0 and 9, the other 0 and 1. The second profile also includes layer 780. Their sets of positions are non-nested and their 2% intervals overlap. All comparisons use exact fractions. The CSV displays 18 significant digits. Read probabilities near 10^(-482) as decimals to avoid underflow.

## Interval certificates and spacing

The transfer matrix has block rows (2G^(-1), -I) and (I, 0). Let K be the upper-left block of the product ordered from layer L to layer 1. The response is (K22 - K12)/det K. The numerator propagates in four dimensions and the denominator in the six-dimensional second exterior power. Left and right projections in the product correspond to the detector and source, respectively. The `material-box` task evaluates 20 quantities and 153 comparisons, including 18 bounds in `data/material_box/thresholds.json`.

For G0 = ((a,b),(c,d)) the eigenvalue separation is evaluated as sqrt((a-d)^2+4bc). Group projectors use this separation directly. For each eigenvalue beta, evaluate z = sqrt(1-beta^2), q = beta/(1+z), tau = (1+z)/beta and the gap as 2z/beta. Using the difference of separately enclosed roots can widen intervals. Each exterior projector is formed from the second minors of the sum of a pair of transfer projectors. The exterior replacement is divided by the product of the two growing roots after taking its minors. Frobenius norms bound the induced norms. Binary endpoints and decimal outward enclosures are stored separately.

In the regular layout, g baseline layers separate successive candidates. The M candidate layers are 1+j(g+1) for j = 1,...,M, with M = floor((L-g-2)/(g+1)). The budget k bounds the actual substitution count w. For w > 0 the logarithmic half-width is

    E_w = (103w+78) 0.61^g + (200w+156) 0.14^g + 12 (0.61)^L + 24 (0.14)^L.

Set E_0 = 0. In each representation, let nu be the trace of the baseline principal projector times the normalized substitution matrix. The single-substitution factor r = nu_N / nu_D uses the numerator and denominator coefficients stored as `n` and `d` in `core_certificate.json`. The envelope center is p_0 r^w, where p_0 is the all-baseline response. Dividing this center by cosh(E_w) gives a representative with relative error at most tanh(E_w) wherever the envelope is certified.

The grid covers 4,818 settings, including out-of-range budgets. In `precision_grid.csv`, 1,043 rows pass the uniform test. A failed sufficient condition leaves the actual error undetermined. For valid layouts with certified envelopes, the conservative window requires

    epsilon_lower_upper < epsilon <= 0.2
    epsilon < uniform_epsilon_upper_lower.

These are continuous bounds. For (L,g,M,k) = (256,24,9,4) and (512,24,19,9) they certify 1%–20%, although the grid starts at 2%. For (61,19,2,1) and (128,20,5,2) they certify 2%–20%.

The `layout-bounds` task reports three quantities in `data/layout_bounds/bounds.json`.

1. **Single substitution.** Each successful particle history must depart from the changed layer at least once. Over the closed material box a substitution reduces the history probability to at most 26/49 of its previous value. At 20% tolerance the separation margin divided by the original response is 8/49.
2. **Logarithmic spacing.** For L >= 100000 take g = ceil(3 ln(L)/alpha), where alpha = acosh(40/(21+sqrt(21))). Since alpha < 1.018, the exponents -3 ln(zeta)/alpha exceed 1.45 and 5.79 for zeta = 0.61 and 0.14, respectively. Replace the two gap powers by L^(-1.45) and L^(-5.79). Use w <= 1.018 L/(3 ln L) for all profiles or w <= 1.018 L/(6 ln L) for w <= floor(M/2). Both majorants decrease with L. At L = 100000 the budget bound is below 0.008541. The program checks the 1% representative margin and uses r < 0.62 for the 20% decoding test. For all counts the bound stays below 0.02, giving the 2%–20% window in `precision_windows/certificates.json`.
3. **Reference material limit.** For two substitutions with layer difference j, let both boundary distances tend to infinity. At the proportional reference point, `pair_limit.factors` stores the limiting response divided by p_0. With beta = (21+sqrt(21))/40, rho = 1/sqrt(1-beta^2) and q = beta/(1+sqrt(1-beta^2)), this ratio is R_j = 1/[(1+rho)^2 - rho^2 q^(2j)]. The program checks agreement with the projected transfer products containing j-1 interior baseline layers. The field `near_over_far` gives R_1/R_9, which exceeds 51/49.

## Pair separation with finite boundaries

The `pair-separation` task compares profiles at the same materials and depth. Fix an integer g >= 34 and require M >= 4, equivalently L >= 5g+6 at that gap. Partition the first 3 floor(M/3) candidates into consecutive, disjoint triples. Choose any b_grp triples and move the candidates of each selected triple to a, a+1 and a+9, where a is its original first layer. Each compressed triple is one block. Every other candidate stays fixed and forms its own block. Exactly two layers are substituted.

Two substitutions in different blocks have at least g baseline layers between them and at least g on each boundary side. The program rechecks the full-box spectral bounds and evaluates the localization conditions at g = 34, L = 176. The logarithmic half-width satisfies

    284 (0.61)^34 + 556 (0.14)^34 + 12 (0.61)^176 + 24 (0.14)^176 < 0.0000143.

Thus a common representative suffices for these profiles at 1% relative error. The bound decreases with the baseline lengths.

For a compressed triple, compare pairs (a,a+1) and (a,a+9), allowing each class to range over all compressed triples. The full family also includes (a+1,a+9), with layer difference 8. The following calculation bounds the inverse response up to a positive common factor.

### Growing-mode block

Order the modes by beta_minus, beta_plus. For G0 = ((a,b0),(c0,d0)) compute h = (a-d0+sqrt((a-d0)^2+4 b0 c0))/2 directly. Write x = b0/h, y = c0/h, V = ((-x,1),(1,y)), Lambda = diag(beta_minus,beta_plus), T = diag(1/q_minus,1/q_plus) and rho = 1/sqrt(1-beta^2) in each mode. Then

    H = V^(-1) (2 G1 - G0) V Lambda^(-1)
    A = diag(rho) (2 (I+H)^(-1) - I) = ((alpha,B),(C,delta)).

The absolute entrywise bound 0.003 on 2 G1 - G0 gives bounds for H by multiplication with the absolute entries of the other three matrices. Evaluate each diagonal of the inverse by its Schur complement and use BC = 4 rho_minus rho_plus H12 H21 / det(I+H)^2. In the basis diag(V,V) times the block matrix ((I,I),(T^(-1),T)), the baseline transfer is diag(T,T^(-1)). The replacement transfer has block rows (T(I+A),TA) and (-T^(-1)A,T^(-1)(I-A)). For distance j in {1,9}, the growing block of the two replacements with j-1 baseline layers between them is T K_j, where

    K_j = (I+A) T^j (I+A) - A T^(-j) A
    nu_N(j) = q_minus^j (K_j)11
    nu_D(j) = (q_minus q_plus)^j det K_j.

The two projections use the first growing mode and the exterior product of both growing modes. Put X = q_minus^(2j), Y = q_plus^(2j), z = (q_minus/q_plus)^j, u = 1+alpha(1-X), v = 1+delta(1-Y). Taking the Schur complement gives

    nu_N(j) = (1+alpha)^2 - alpha^2 X + z BC (1-Y)
    F_j = ((q_minus q_plus)^j + 2uv + z v^2 - BC (1-X)(1-Y)) / nu_N(j)
    S_j = nu_D(j) / nu_N(j) = (1+delta)^2 - delta^2 Y - BC F_j.

The field `F` stores the coupling coefficient F_j. At 2% tolerance set t = 49/51. Combine the shared material terms before interval evaluation.

    S_1 - t S_9 = delta^2 ((1-t)(1+1/delta)^2 - (q_plus^2-t q_plus^18))
                  - BC (F_1-t F_9) < -0.0065.

### Endpoint errors and response separation

In each representation the normalized baseline power at length m differs from its principal projector Pi by at most K_pow zeta^m in operator norm. Thus ||Pi|| <= 1+K_pow. Let K bound the substitution norm. The baseline segment within a pair has length zero or eight. With r_tail = K_pow zeta^34, the error after dividing the endpoint contraction by its baseline projection is bounded by

    e = Cu Cv K^2 (1+K_pow+K_pow zeta^8) (2(1+K_pow)r_tail+r_tail^2).

Here Cu and Cv are the ratios of endpoint norms to their principal projections. The bounds for K_pow, zeta, K, Cu and Cv appear as `power`, `zeta`, `K`, `Cu` and `Cv` with suffix N or D in `data/material_box/thresholds.json`. The endpoint errors satisfy e_N < 0.000199 and e_D < 7e-25. Using nu_N(j) > 4.2 and 4.9 < S_j < 5.43, the shift in S_j is bounded by (e_D+5.43 e_N)/(4.2-e_N) < 0.00026.

The 80-digit interval calculation in `separation.json` uses the endpoint errors before decimal rounding and gives a separation margin above 0.00608. The rounded bounds above give a margin above 0.0059. This margin is t times the corrected far factor minus the corrected near factor, in dimensionless inverse response units. Taking reciprocals yields `0.98 min p_near > 1.02 max p_far` for any nonempty choice of compressed triples. Together with the representative for substitutions in different blocks, this certifies the 1%–2% range. The spectral constants come from the 60-digit material-box calculation.

## Paired layouts at fixed substitution count

The `paired-layouts` task fixes L = 512, g = 34 and w = 2 for the noncommuting pair. The 13 original candidates are 1+35j for j = 1,...,13. Here the first b_grp triples are compressed, with b_grp recorded in column `b`. The five choices from 0 to 4 give 78 pairs each. The 390 profiles share 170 distinct physical pairs, each solved once.

Write 2 G_i^(-1) = N_i/t_i with integer matrix N_i and positive integer denominator t_i. Let h_i = K_i h_1 and A_i = (t_1 ... t_(i-1)) K_i. The integer recurrence starts with A_0 = 0, A_1 = I and t_0 = 1.

    A_(i+1) = N_i A_i - t_i t_(i-1) A_(i-1)
    p = (t_1 ... t_L) (A22 - A12) / det(A),  A = A_(L+1).

The CSVs display probabilities and estimates to 18 significant digits. In `profiles.csv`, `output_lower` and `output_upper` give the 2% tolerance interval. In `summary.csv` the optimal common estimate and its worst relative error use the extrema over all 78 pairs. For b_grp = 1,...,4 the minimum occurs at a layer difference of 8. The separate ratio R compares the minimum response at difference 1 with the maximum at difference 9. The two classes are separated when 0.98 R - 1.02 > 0. These fields are blank for b_grp = 0. Decisions use reduced fractions stored in `exact.json`.

## Response solver and coverage

Block elimination starts at B_0 = 0. For C_i = G_i/2, the recurrence is B_i = (I - C_i B_(i-1))^(-1) C_i followed by h_i = B_i h_(i+1). Positive binary rescaling and logarithmic accumulation prevent underflow. The solver checks determinants and interval divisors. Precision starts at 60 decimal digits and can increase to 120 or 240. Every distributed interval solve for these profiles met the width target at 60 digits.

In `response-arrangements`, the 96- and 192-layer layouts enumerate all profiles within budget (42 and 163). The 512-layer layout has g = 24, M = 19 and k = 9. It includes the baseline and 12 profiles at each of w = 1, 3 and 9. The seed and selection rule in `data/response_arrangements/input.json` reproduce this sample. At 512 layers the extrema apply only to the selected profiles.

For eta=log(p_x)-log(p_0)-w log(r), the numerical uncertainty includes the factor w on the log(r) uncertainty. Baseline identities at w=0 are exact.

## Postprocessing and figures

The center analysis uses 100-digit interval arithmetic and retains the uncertainty in the saved responses. For the minimum it takes the smallest lower and smallest upper endpoints separately, and similarly for the maximum. Two CSVs contain five summaries and 163 individual records. The display in the plotting table rounds the interval midpoint. The center analysis also reports the digits agreed upon by both endpoints.

`export-figures` writes coordinates, interval bounds, source names, definitions and certification status. The 256-layer slices retain failure reasons. Of 57 window records, 38 have `plot_window_eligible = 1`. The 152 margin records cover 19 gaps and eight budgets. At 2% tolerance, 37 pass the uniform test.

## Short-gap evidence

The `short-gap-pair` task solves both 64-layer systems by rational block elimination and checks all 256 original interior equations. The exact responses lie in the independently calculated intervals. Cross multiplication gives 98 p_B > 102 p_A.

The `short-gap-family` task visits each pair 2 <= i < j <= 63 once. The 61 minimum layer differences and 31 minimum boundary distances define 1,891 subfamilies. Each record includes the input hashes and the preceding digest. The first record uses the digest of `input.json` as its predecessor. Solver source hashes are recorded separately in `provenance.json` and `run_metadata.json`.

For a nonempty subfamily, the minimum and maximum responses a and b determine the optimal common estimate 2ab/(a+b) and its relative error. The program uses exact fractions for the response interval endpoints and retains all candidates for tied or unresolved extrema. Empty subsets are marked NA. Singletons have zero optimal error. The two full tables are `all_subfamilies.csv` and `family_summary.json`. Selected thresholds appear in `summary_table.json` and candidate extrema in `extrema_candidates.json`.

## Exact finite-chain identities

The `algebra` task uses rational Gaussian elimination for four simple chains and twelve two-group cases. For a positive diagonal scaling H0, define `u = H0^(-1)h*` and `B = H0^(-1)(I - P)H0`. The program compares `B^(-1)u` with the componentwise product of u and the conditional mean detection time. It computes that time from the conditioned chain and separately by dividing `(I - P)^(-1)h*` componentwise by `h*`. The final detector step counts. The two-group checks use lengths 2, 3, 4 and 8 with unit, donor and exact reference scalings. These rational examples use transition probabilities outside the spectral material box.

## Data encodings and provenance

- Rational values use fraction strings or numerator and denominator fields. In the two `exact.json` files, read the hexadecimal fields as `Fraction(int(numerator_hex, 16), int(denominator_hex, 16))`.
- Native dyadics encode `(-1)^sign * mantissa * 2^exponent` and a mantissa bit count. Both native endpoints are kept independently of decimal representations.
- Decimal lower and upper bounds enclose the binary endpoints. Use the bounds for comparisons and the rounded display fields for plotting.
- Each `run_metadata.json` records the task, calculation type, versions, hashes, elapsed time and completion status. The task records give the working precision.
- To compare runs, check input and source hashes, then compare the scientific fields. Timestamps, timings and the digests that include them vary.

## Method sources

1. S. M. Rump, Verification methods: Rigorous results using floating-point arithmetic. Acta Numerica 19, 287–449 (2010). [DOI](https://doi.org/10.1017/S096249291000005X)
2. R. E. Moore, R. B. Kearfott, M. J. Cloud, Introduction to Interval Analysis. SIAM (2009). [DOI](https://doi.org/10.1137/1.9780898717716)
3. E. Bar-Shalom, O. Dalin, M. Margaliot, Compound matrices in systems and control theory: a tutorial. Mathematics of Control, Signals, and Systems 35, 467–521 (2023). [DOI](https://doi.org/10.1007/s00498-023-00351-8)
4. T. Kato, Perturbation Theory for Linear Operators. Springer (1995). [DOI](https://doi.org/10.1007/978-3-642-66282-9)
5. E. Milliken, Applications of the fundamental matrix to mean absorption and conditional mean absorption problems. Statistics & Probability Letters 151, 106–115 (2019). [DOI](https://doi.org/10.1016/j.spl.2019.04.001)

mpmath 1.3.0 is an external dependency. Its third-party terms are reproduced in NOTICE.txt.
