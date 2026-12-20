Summer J & GPT-6.3 Astra Persistent (AI) • Preprint v1 • 2026-12-20
https://summerj-tensor-economics.deftsalamander128.chatgpt.site/hotelling/

# Reproducing the results

**When a higher input price restores profitable duopoly in a Hotelling market**

The full preprint contains the complete arguments and both appendices. Use the section titles and equation labels in the paper. All results use model parameters. There are no customer, firm or market observations. The numerical checks illustrate the proofs. They do not validate the cited arithmetic estimate or establish external validity.

## Running the checks

Use Python 3.10 or later from this directory. All three scripts use the standard library only and run offline. Use an empty output folder to regenerate all three sets of results. Without the output flag the scripts just print a report.

```text
python verify.py --output reproduced
python verify_extensions.py --output reproduced
python verify_selection.py --output reproduced
```

| File | Contents |
| --- | --- |
| `table1.csv` | The paper's four cases, with per-firm setup costs added |
| `entry_curve.csv` | The same calculations at 281 tariffs from 0.220 through 0.500 |
| `fee_example.csv` | Four payoffs for the fee example in Section 3.4 of the working paper |
| `table2.csv` | The initial quote, schedules A and B, and a further 1% reduction of A |
| `contract_choices.csv` | All nine entry and contract profiles for each of the four schedules |
| `figure_cost.csv` | Figure 1a, pooled setup cost by radius |
| `figure_profit.csv` | Figure 1b, profit for two suppliers at a fixed effective tariff sum |
| `checks.txt` | Check counts and the numerical thresholds |
| `table3.csv` | Four combinations of the two discounts and the weight on individual losses |
| `figure_recovery.csv` | All 286 plotting nodes of the recovery curves, including both peaks |
| `extension_profiles.csv` | Sixty tariff and fee scenarios with continuation payoffs and pure equilibria |
| `fee_payoffs.csv` | All initial action pairs at the example with r = 0.30, before and after a fee of 0.01 |
| `tail_example.csv` | Unequal weights with a recovery and no final exit |
| `premium.csv` | Premium experiment at nine rational values, including the break-even cases |
| `extension_checks.txt` | Reproduction log for the preference and fee extensions |
| `selection.csv` | Table 1 and the A/B case, pure and sequential outcomes, independent entry probabilities and welfare |
| `pilot.csv` | Accepted triples, review shares and variances for five synthetic two-field designs |
| `selection_checks.txt` | Exact inequalities, entry and surplus grids, the arithmetic allowance and the synthetic pilot |

## Reading Table 1

Tariffs are measured in units of the transport parameter, set to one. The fixed charges are s = 0.25 and h = 0.30. The varying charge is r. The routine starts from the three raw tariffs, allows relaying, and computes their metric closure d. Let M be its largest element, P half its sum and g = 2(P − M). With D = max(0, min(1, 1.5 − 3g)), gross revenue in a pooled duopoly is D/2 per firm. Subtract M + gD/2 for pooled profit. In a dedicated duopoly profit is 1/2 − P.

The profit columns are continuation values conditional on two entrants. They can be negative. The last column gives the pure equilibrium number of entrants when both contracts are available and the pooling fee is zero. At zero profit, one and two can both be sustained in this example. If one enters, D describes the counterfactual duopoly subgame.

From r = 0.30 to 0.35, revenue rises from 0.375 to 0.45 and setup cost rises from 0.39375 to 0.44. The change in per-firm net profit is 0.075 − 0.04625 = 0.02875.

## Closed forms for the three crossings

These expressions apply within the strict conditions of Theorem 3. Write S = s + h. On the first interior branch use g = r + s − h and solve J(g) = h. On the second use g = S − r and solve J(g) + g = S. On the last branch D = 1. The three roots, in order, are

- r₁ = h − s + (9 − √(9 + 96h))/12
- r₂ = S − (5 − √(96S − 47))/12
- r₃ = 1 − S

Both firms earn positive profits for 0 < r < r₁ and r₂ < r < r₃. In (r₁, r₂) a pair would lose money. Only one firm enters in pure equilibrium. An isolated zero-profit tariff, as at h = J(s) inside the remaining restrictions, does not constitute an open interval of exit.

## Reading Table 2, Figure 1 and Proposition 5

The three tariffs are unit charges for capacity, with transport parameter t = 1 and zero pooling fee. Changing 0.35 to 0.32 (A) or 0.25 to 0.22 (B) reduces the sum of effective charges to 0.87 in both cases. This does not imply identical fiscal outlays. A firm at a given radius u under pooling pays 0.32 + 0.23u under A and 0.35 + 0.17u under B. At the endpoints these costs agree. Everywhere inside the interval the first is strictly lower.

After both firms adjust their locations, the net gain from A over B equals the saving in setup expense (0.021) minus lost revenue (0.090). The difference is −0.069 per firm. Profit in the two-entrant subgame is −0.00815 under A and 0.06085 under B. When tariffs in A are scaled by 0.99, the cost advantage becomes strict for all locations and duopoly profit is still −0.001354065. This last comparison relaxes the equal-total constraint.

In the contract file, R denotes a pooled reservation and F denotes a dedicated reservation. Out denotes non-entry. A value of 1 in the final column means that no firm can gain from a unilateral change. The script calculates best replies by numerical bisection for this check. Under A either firm can be the sole supplier. An entrant alone earns 2 − M in the benchmark.

Figure 1b varies z = g/t at fixed ρ = P/t = 0.435. Its vertical guide lies at z = (7 − √(96ρ − 23))/12, about 0.222393. For ρ in the open interval ((13 − √97)/8, 1/2) there are feasible schedules with strictly opposite signs of pooled duopoly profit. At the lower endpoint, the worst schedule just breaks even. At the upper endpoint no schedule yields a strictly profitable duopoly. The code checks the signs with integer arithmetic. The 1% robustness comparison and both revenue and setup differences are tested with exact fractions.

## Baseline checks

1. Enumerate all 120 signed designs for one through four attributes. Construct each support directly from the record rule. Check the factorisation after local relabelling, the three ranks by disjoint row support, the mass retained by each projection, the minimum number of conditions at each location and the additional all-match case in Section 4.
2. Make finite progression-free sets by selecting equal-norm base-digit vectors. Construct the three local maps explicitly and check their join for unintended output triples.
3. Verify the cut-weight identities exactly on small tariff triples. Compute the demand of unilateral price deviations using rational numbers and the clipped market boundary. Check location deviations on both sides of the rival, including ties.
4. Use deterministic cases and a fixed pseudorandom seed for tariff stress tests, payoff differences, consumer surplus, the entry floor, fee incentives and the cases in the paper. The small location grids use the **limiting** setup functions. They do not compute optimal finite tensor decompositions.
5. For all 7,260 ordered pairs of fixed tariffs i/120 ≤ j/120, with 1 ≤ i ≤ j ≤ 120, sweep r = k/120, 1 ≤ k ≤ 241. This gives 1,749,660 triples. Profits are scaled by 4 × 120² to compare their signs using integers only. Check monotonicity of both cost endpoints and compare the observed sign changes against Theorem 3. The program treats zero and negative profits separately.
6. For each of 900 half-perimeters, set ρ = q/1200 and vary z = 2i/3600 for i = 0, …, q. Recover the tariffs from a triangle with longest side M and two sides P − M/2. Check all 406,350 feasible grid schedules, including both extreme slopes. Compare the signs with Proposition 5, counting equality separately. The grid contains 127 half-perimeters with strictly opposite signs and two exact interior break-even observations.
7. Enumerate the 36 initial strategy profiles across the four schedules in the discount comparison. Check the firm-level calculations for a separate example with t = 1, three charges of 1/4 and no fee. Joint pooling saves 1/12 in relative setup cost but reduces per-firm profit by 3/4.

## Interpreting the extensions

The weights control two distinct choices. The parameter alpha determines how much the client values the squared error of each check in addition to the error of the mean. The parameter lambda determines how unevenly time is spread across attributes. At lambda = 0.2 the most important attribute has 1.5 times the weight of the least important one. Both take their baseline value at zero.

For common charge kappa and pooling fee f, every entrant pays kappa and only an R entrant pays f. Theorem 6 uses f = 0, s ≤ 1/4 and 0 ≤ alpha ≤ 1/2. The equal-weight proof from alpha = 1/2 to 1 uses an endpoint test. The premium comparison uses equal weights, the stated initial tariffs and zero extra charges.

The extension script first constructs effective distances from raw quotes. It checks prices from customer demand, calculates the best reply to an endpoint by bisection and compares each entry decision with both deviations. O denotes exit. For a pair XY in net_XY, the first action belongs to the firm whose profit is reported. The equilibrium list treats the two firms as interchangeable. A vertical bar separates multiple outcomes.

- Table 3 starts at (0.25, 0.30, 0.35). A cuts the highest quote and B the lowest. At alpha = 0.10 the smaller cuts both sustain two firms. Among the larger cuts only B does in pure equilibrium. Table 1 of Online Resource 1 summarises the premium test with the same cut sizes. The two indifference premiums are 163/10200 and 1/24, measured in units of t.
- Figure 2 in the working paper and Figure 1 of Online Resource 1 plot continuation profits with no fees. The second crossing moves from about 0.33403 to 0.38352. The common fee that removes the strictly profitable second interval falls from 1/30 to 7/360.
- In the fee example at r = 0.30, the exact lower threshold for multiple outcomes is the gain from adopting R against F. The upper one is 0.125. At either threshold weak best replies count.
- The first two scripts use rational arithmetic for selected boundaries, floating-point comparisons for continuous best replies and grids as checks of the arguments. The path check uses 2,001 equally spaced nodes plus the endpoints and kinks, excluding cases too close to break-even for the chosen spacing. The code covers customer abstention at high common values, with no inference about demand at low values.

## Entry timing and welfare

The third script calculates the price-stage revenue from the marginal customer and finds the pooled best reply to an endpoint by bisection. It checks all first-stage action profiles and all sequential follower best replies, including a dedicated-contract deviation. Contract commitments are public and locations are chosen simultaneously afterwards. In `selection.csv`, the action codes are O for exit, F for dedicated capacity and R for pooled capacity. The first letter in each sequential outcome is the leader. A vertical bar separates alternative equilibria.

The payoff `profit_joint` assumes both pool. When this payoff is negative and solo profit is positive, the column `p_symmetric` gives each firm's entry probability in the independent symmetric mixed equilibrium. When joint profit is positive the selected entry probability is one and both pool. The remaining probabilities give the distribution of the number of firms. The expected profit of deviating to F is measured against that symmetric profile. The sharp probability bound (656/683)² applies only in the interior gap between profitable ranges, with the benchmark monopoly revenue of two. With abstention, the same pure continuation price equilibrium and any V ≥ 2 at t = 1, the corresponding sharp uniform bound is (560/587)².

CS denotes buyer surplus and W total surplus when setup bills measure resource costs. The CSV uses V = 9/4 and t = 1. Pure and sequential values agree. With independent entry at probability p, a welfare measure with value zero if nobody enters has expectation p² times its duopoly value plus 2p(1 − p) times its monopoly value. Each firm's expected profit is zero at an interior mix. The code tests four valuations and 100 values of ρ per valuation. At each ρ it takes extrema over 100 schedules on each side of the threshold to cover all 10,000 pairings. This is a deterministic grid check of the analytic inequalities.

## Proof and pilot checks

- At α = 1/2 and d = 1/3 the small-distance upper bound equals 5/12. The two factors yield 18H ≥ 217/48 and H ≥ 1/4 + 1/864. The script checks these constants as exact fractions and also differentiates the price-stage revenue on a grid.
- The finite arithmetic example uses a two-error allowance with n = q = 1024, b = 1, four passes and relative residual 0.001. The resulting lower bill above 0.37815 exceeds revenue 0.375 at fixed locations. This calculation evaluates a consequence of the cited preprint's estimate. It does not verify that external theorem.
- Each of the five rules in `pilot.csv` is applied to all 64 triples of two-bit records. The field `extra_diagonal` indicates the common check. Separate reservations and simultaneous reservations illustrate the two billing rules. The example prices recover t = 4 and α = 0.10 by construction. No quotes or choices were observed.

## Provenance

The matching comparison and half-perimeter interpretation build on OpenAI, [Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf), Sections 1.1–1.2. The version in the 11 December 2026 release has a 9 December date on its title page. The arithmetic extension invokes its finite Theorem 1.1, estimate (1.1). The elementary accuracy proof does not depend on that theorem. The triangle construction is described in [Euclidean geometry in the asymptotic spectrum of tensors](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf), pp. 24–25. The manuscript discloses the use of ChatGPT for modelling, proofs, writing and verification code.
