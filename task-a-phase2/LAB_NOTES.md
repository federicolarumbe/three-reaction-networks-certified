# Task A, Phase 2: open cases from Banaji, Boros and Hofbauer

Source: Banaji, Boros, Hofbauer, "Oscillations in three-reaction quadratic mass-action systems" (Stud. Appl. Math. 2024; https://arxiv.org/pdf/2304.02303). Section 6 leaves three questions open:

1. Can the planar networks of cases 9 and 10 (sources {2X, X+Y, Y} or {2X, X+Y, 0}) that admit no Andronov-Hopf bifurcation still have a limit cycle? The paper names one example it could not resolve.
2. Are there quadratic (3,3,2) networks with a nondegenerate Andronov-Hopf bifurcation that is not inherited from a smaller network?
3. Which quadratic, trimolecular (2,4,2) networks admit Andronov-Hopf or Bogdanov-Takens bifurcations? This one is already answered by the same authors in "Bifurcations in planar, quadratic mass-action networks with few reactions and low molecularity" (Nonlinear Dynamics 2024, https://arxiv.org/pdf/2406.13451): 198 networks with Andronov-Hopf and 33 with Bogdanov-Takens. Set aside here.

## Result 1: the paper's named example has no periodic orbits, for any rate constants

Network: 2X -> 3X + 2Y (k1), X + Y -> 0 (k2), Y -> X + Y (k3).
ODE: x' = k1 x^2 - k2 x y + k3 y, y' = 2 k1 x^2 - k2 x y.

**Theorem.** For all positive k1, k2, k3, the system has no periodic orbit in the positive quadrant. In particular it has no limit cycle.

**Proof** (every step is checked symbolically in `code/dulac_proof.py`; output in `dulac_proof_output.txt`):

1. Rescale x = (k3/k2) u, y = (k1 k3 / k2^2) v, and time by k2/(k1 k3). The system becomes
   u' = u^2 - u v + v, v' = c (2u^2 - u v), with c = k2/k1 > 0.
   This is a diffeomorphism of the open quadrant composed with a time rescaling, so periodic orbits correspond one to one.
2. Case 0 < c < 4/3. Take the Dulac function B = u^(-2/3) v^(-K/c) exp(u/3 - v/(6c)), with K = 4/3 - c > 0. Then
   div(B F) = B/(u v) * E, where E = -(1/6) u^2 v^2 - 2K u^3 + 2K u^2 v - (2/3) v^2.
   By weighted AM-GM (weights 1/4, 1/2, 1/4), 2K u^2 v < (1/6) u^2 v^2 + 2K u^3 + (2/3) v^2 whenever 16 / (9 K^2) > 1, that is K < 4/3, which holds for every c > 0. So E < 0 on the open quadrant.
3. Case c >= 4/3. Take B = u^(-2/3) exp(u/3 - v/(6c)). Then E = u^2 (-c v - v^2/6 + 4v/3) - (2/3) v^2 < 0, because -c + 4/3 <= 0.
4. In both cases div(B F) < 0 on the simply connected open quadrant, which is invariant. By the Bendixson-Dulac criterion there is no periodic orbit.

Consistency check: the unique positive equilibrium (u, v) = (2, 4) has trace -2c < 0 and determinant 4c > 0, so it is always stable and never undergoes a Hopf bifurcation. Integrating backward from points near it (`code/explore.py`) always leaves the quadrant, so no cycle surrounds it, which agrees with the theorem.

Novelty: I found no later paper that settles this example. Search on 2026-12-07; worth a check by an expert.

## Result 2: open question 1 for all networks with targets of at most 5 molecules

Scope: planar, three-reaction networks with sources {2X, X+Y, Y} (case 9) or {2X, X+Y, 0} (case 10), whose target complexes have at most 5 molecules. That includes the paper's example, which has target 3X+2Y.

Networks without a positive stoichiometric kernel have no positive equilibrium. A planar periodic orbit must surround one, so those networks have no cycles. That leaves 1,166 networks of rank 2 with a positive kernel: 710 in case 9 and 456 in case 10. Each has exactly one positive equilibrium for every choice of rate constants.

After rescaling, the system is u' = c1 u^2 + c2 u v + c3 s, v' = r (d1 u^2 + d2 u v + d3 s), with s = v (case 9) or s = 1 (case 10). Only one parameter, r > 0, remains.

| Outcome | Networks | Argument |
| --- | --- | --- |
| Admit an Andronov-Hopf bifurcation | 22 (all case 9) | Already in the paper's Theorem 9; not the open question |
| No periodic orbit: saddle | 264 | The only equilibrium has index -1, and a periodic orbit must surround index +1 |
| No periodic orbit: monomial Dulac function | 851 | B = u^a v^b with fixed rational a, b; every coefficient of u v div(BF), as a polynomial in u, v, r, has one sign. Rechecked independently |
| No periodic orbit: Dulac functions whose exponents depend on r (two families, below) | 29, including the named example | Proved for every r > 0 |

Every network in the 22-network Hopf row satisfies the paper's Theorem 9 conditions, and no other network does. This cross-checks the enumeration.

**Result: up to target molecularity 5, open question 1 is settled.** No network in case 9 or 10 that lacks an Andronov-Hopf bifurcation has a periodic orbit, for any rate constants.

### The two families (`code/family_proofs.py`, output in `family_proofs_output.txt`)

Notation: u v div(BF)/B is the quantity whose sign the Dulac criterion needs.

- **Family A.** c = (1, -1, c3), d = (2, -1, d3), with d3 >= 0 in case 10 and d3 in {0, 1} in case 9. Any c3.
  - Dulac function: B = v^(-2/r) in case 10, and B = v^(-(2 + d3 r)/r) in case 9.
  - Then u v div(BF)/B = -u [ (2u - v)^2 + r u v + (non-negative terms) ] < 0.
  - This includes the paper's named example, and gives a simpler proof than Result 1.
- **Family B** (case 9). c = (c1, -1, c3), d = (d1, 0, -1), with c3 >= c1/d1.
  - Dulac function: B = u^(-2) exp(u/S - c1 v/(S d1 r)), where S = c3 + c1/d1.
  - Then u v div(BF)/B = -v^2 (2c3 - 2u + u^2/S) - r u v < 0. The quadratic in u has discriminant 4(c1 - c3 d1)/(c1 + c3 d1) <= 0.

Both families hold for every value of c3, so their members are settled at every target size. `code/check28.py` re-derives each of the 29 cases directly from its own equations.

How these were found: substitute B~ = b r and Q~ = q r for the Dulac function u^a v^b e^(pu+qv). The sign condition then becomes jointly affine in the Dulac parameters and r. A convex (AM-GM / relative-entropy) search (`code/age.py`) showed certificates exist for every r, and their shape suggested the closed forms.

### Beyond target molecularity 5

`code/big_enum.py` repeats the screen up to target molecularity 8. Of the networks that are not saddles and not Hopf networks:
- 3,323 have fixed monomial Dulac functions;
- 140 fall in families A or B;
- 181 fall outside all of these, for example d = (2, -1, d3 >= 2) or d = (3, -1, d3).

Settling those, and finding a family-wide argument for every target size, is what remains of open question 1.

## Result 3: all 181 leftover networks up to target molecularity 8 are settled

Every one of the 181 has no periodic orbit for any rate constants. All 181 have c2 = d2 = -1 and a unique positive equilibrium. Certificates (`cert181.json`) are checked by `code/check181.py`, which rebuilds u v div(BF)/B from the equations, splits it as P0 + r P1 and checks both parts are <= 0 on the open quadrant with an exact cylindrical-decomposition sign test (`code/cadcheck.py`). Output: `check181.out`, "verified 181 of 181".

| Group | Networks | Dulac function B | Holds for |
|---|---|---|---|
| A' (generalized family A) | 148 | v^(-2 c1 / r), times v^(-1) in case 9 when d3 > 0 | c1 = 1 with d1 >= 2, or c1 = 2 with d1 = 4; d3 >= 0; any c3 |
| B' (generalized family B) | 24 | u^(-2) exp(u/S - c1 v/(S d1 r)), S = c3 + c1/d1 | case 9, d3 = -1, c1 (1 + 2 c3) <= c3 d1 |
| Group 2, rational | 8 | u^a v^(Bt/r) exp(p u + Qt v/r), one rational (a, Bt, p, Qt) per network (Bt shifted by -r in case 9 when d3 > 0) | c = (2,-1,c3), d = (3,-1,d3) |
| Group 2, Lienard | 1 | see below | case 10, u' = 2u^2 - uv + 4, v' = r(3u^2 - uv + 2) |

The last network is special: its equilibrium (sqrt 2, 4 sqrt 2) sits exactly on the fold of the fast nullcline for every r, so as r -> 0 it is a canard-type point, and no Dulac function with rational parameters works for small r (the gradient conditions at the equilibrium force a = 1, which breaks the sign condition near u = 0). Writing w = v - r u turns it into a Lienard system, which suggests B = exp(k (v - r u)) / u with the irrational k = -(2 - r)/(sqrt 2 r). Then u div(BF)/B = (sqrt 2 (2 - r) h(u) - 8)/2 with h(u) = -u^3 + sqrt 2 u^2 + 2u, whose maximum on u > 0 is h(sqrt 2) = 2 sqrt 2, so the divergence is at most -2r/u < 0 for 0 < r < 2. For r >= 2, B = 1/u gives u div(BF)/B = (2 - r)u^2 - 4 < 0.

Numerical cross-check (`code/cyc181.py`, `cyc181.json`): backward-time integration from near the equilibrium for 13 values of r from 10^-3 to 10^3 never stays bounded, so no unstable cycle was seen in any of the 181 (0 flagged).

## Result 4: open question 1 is settled for cases 9 and 10 at every target size

**Theorem.** Let a planar three-reaction mass-action network have sources {2X, X+Y, Y} (case 9) or {2X, X+Y, 0} (case 10), with targets of any size. If it admits no Andronov-Hopf bifurcation, then it has no periodic orbit for any rate constants.

Write the rescaled system as u' = c1 u^2 + c2 u v + c3 s, v' = r (d1 u^2 + d2 u v + d3 s), with s = v (case 9) or s = 1 (case 10). The targets force c1 >= -2, c2 >= -1, c3 >= 0, d1 >= 0, d2 >= -1, and d3 >= -1 (case 9) or d3 >= 0 (case 10). Without a positive equilibrium, or with a saddle, there is no cycle. Otherwise the equilibrium is unique and the network is "non-Hopf" when m11 m22 >= 0 for its Jacobian diagonal. Every such network falls in one of five rules:

| Rule | When | Dulac function | Divergence |
|---|---|---|---|
| R1 | the numbers -c3, c1, -d1 (and -d3 in case 10) all have one sign; in particular whenever c1 <= 0 | 1/(uv) | c1/v - c3/u^2 - r d1 u/v^2 (case 9) |
| R2 | c2 >= 0 | 1/(u^2 v) | -c2/u^2 - 2c3/u^3 - r d1/v^2 (case 9) |
| FB (family B) | case 9, c2 = -1, d2 = 0, d3 = -1, c1 <= c3 d1 | u^(-2) exp(u/S - c1 v/(S d1 r)) | see Result 2 |
| T10 | case 10, c2 = d2 = -1, a^2 = (c3-d3)/(d1-c1) > 0, c1 a^2 <= c3 | exp(-(c1-r)(v - r u)/(r (d1-c1) a)) / u, or 1/u when r >= c1 | g(u)/u with g = -(m/a)u^3 + m u^2 + m a u - c3, m = c1 - r; g <= m a^2 - c3 < 0 |
| T9 | case 9, c2 = d2 = -1, c1 > 0, d3 < c3, equilibrium u* = c3 + c1(c3-d3)/(d1-c1) with c3 < u* <= 2 c3 | (u-c3)^(K(d3-c3)-1) exp(K(v - r u)/r), K = -c1/((d1-c1) u*), on the half-plane u > c3 | N(u)/(u-c3) with N = -(c1/u*) u [(u-u*)^2 + u*(2c3-u*)] - r (u-c3)(u-d3) < 0 |

T9 needs one more step: every periodic orbit lies in u > c3. At its leftmost point u' = 0, so c1 u^2 = (u - c3) v with v > 0, which forces u > c3. That half-plane is simply connected, so Bendixson-Dulac applies there.

T9 and T10 come from a Lienard-type change of variables, w = v - r u, which removes the uv term from v'. They contain the generalized families A and B of Result 3 as special cases, and the canard-type network.

**Why the five rules cover every non-Hopf network.** If c1 <= 0, R1 applies. If c2 >= 0, R2 applies. Otherwise c1 > 0 and c2 = -1.
- d2 >= 0, case 10: v' has only nonnegative terms, so there is no positive equilibrium.
- d2 >= 0, case 9: for the same reason d3 = -1.
  - d2 = 0: the non-Hopf condition is exactly c1 <= c3 d1, so FB applies.
  - d2 >= 1: an equilibrium needs c3 < u < 1/d2, so c3 = 0. Then J11 = c1^2/(c1 d2 + d1) > 0 and J22/r = -d1/(c1 d2 + d1). If d1 > 0 this is a Hopf network. If d1 = 0, R1 applies with divergence c1/v > 0.
- d2 = -1, case 10: J22 = -r a < 0, so non-Hopf means J11 = (c1 a^2 - c3)/a <= 0, which is T10.
- d2 = -1, case 9: det J = r c1 u*^2 (c3 - d3)/(u* - c3), so a non-saddle has d3 < c3, hence J22 = r(d3 - u*) < 0. Non-Hopf then means J11 = c1 u* (u* - 2c3)/(u* - c3) <= 0, which is T9.

Checks:
- `code/general_proofs.py` (output `general_proofs_output.txt`) verifies each divergence identity and Jacobian formula above symbolically, with symbolic coefficients and r.
- `code/structural.py` (output `structural_output_11.txt`) enumerates every case 9 and 10 network with targets up to 11 molecules. Every non-saddle, non-Hopf one is caught by a rule (0 uncovered; R1: 8,351, T9: 484, T10: 465, FB: 355).
- Result 3's exact per-network certificates and numerical cycle search remain as independent cross-checks up to molecularity 8.

So, for cases 9 and 10, the answer to open question 1 is no: without an Andronov-Hopf bifurcation, there are no limit cycles.

## Next

- Open question 2: (3,3,2) networks.
- Write the Result 4 theorem up as a short note, or formalize it in Lean. It needs only Bendixson-Dulac and polynomial identities.
