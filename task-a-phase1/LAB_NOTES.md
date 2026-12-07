# Task A, Phase 1: reproducing Banaji and Boros (2023)

Run on 2026-12-06. Source paper: https://arxiv.org/abs/2207.04971v3

## Result

Every published count was reproduced.

| Quantity | Paper | This run |
| --- | --- | --- |
| Dynamically nontrivial bimolecular (3,4,3) networks, up to isomorphism | 14,670 | 14,670 |
| Their dynamical-equivalence classes | 9,259 | 9,259 |
| Nondegenerate networks | 10,853 | 10,853 |
| Their dynamical-equivalence classes | 6,486 | 6,486 |
| Networks with a nondegenerate Hopf bifurcation | 136 | 136 |
| Their classes | 86 | 86 |
| Classes with a supercritical Hopf bifurcation | 57 | 57 |
| Classes with a subcritical Hopf bifurcation | 54 | 54 |
| Classes with both | 25 | 25 |
| Classes that pass the eigenvalue tests but have no nondegenerate Hopf bifurcation | 1 | 1 (2 networks, indices 1311 and 2844, both containing the Lotka reactions X+Z -> 2X, X+Y -> 2Y; first Lyapunov coefficient numerically zero) |

"(3,4,3)" means 3 species, 4 irreversible reactions, stoichiometric rank 3.

## Method

1. `enumerate_nets.py`: all sets of 4 distinct reactions between the 10 bimolecular complexes on 3 species. Keep those whose 1-dimensional kernel is strictly positive, up to species relabelling.
2. For each network, the Jacobians at positive equilibria are exactly M diag(h), h > 0, where M = Gamma diag(v) Y^T and v is the positive kernel vector. Nondegenerate means det M != 0.
3. `sweep3.py`: a Hopf point needs a2 > 0 and G = a1*a2 - a3 = 0 with a transversal crossing (nonzero gradient), where a1, a2, a3 are the characteristic-polynomial coefficients. The zero curve of G is traced exactly in one variable while the other is swept on a log grid. Four spurious near-origin hits were removed by hand: their G is positive definite near the origin.
4. `lyap.py`: at about 200 points on each network's Hopf curve, rate constants are built so that the point is an equilibrium. The first Lyapunov coefficient is then computed with Kuznetsov's formula, in floating point.
5. `dyneq.py`: networks are grouped as dynamically equivalent when, after relabelling species, every source complex generates the same cone of reaction vectors. That gives the same set of mass-action ODEs.

## Phase 1b: exact certificates (2026-12-06)

All 136 networks now have a checked certificate for a nondegenerate Hopf bifurcation. Every class also has one for each claimed type, which gives 57 supercritical, 54 subcritical and 25 both, as in the paper.

- `hopf_certificates.json`: 178 certificates, one per network and Hopf type. Each gives an exact equilibrium (via h = 1/x), the rate constants that make it an equilibrium, and the sign of the first Lyapunov coefficient.
  - 172 use only rational numbers.
  - 6 (networks 6557, 6562, 6568, 7178, 7296 for the subcritical case) use one exact square root, because no rational point was found where the coefficient is positive.
  - 8972's subcritical point is rational.
- How the certificates were found: `gen_cert.py`, `gen_extra.py`, `gen_alg.py`. The sign of the first Lyapunov coefficient comes from exact arithmetic in Q(sqrt(r), i), implemented in `qfield.py`.
- `checker.py` is the independent checker. It uses only SymPy and shares no code with the search. For each certificate it checks:
  - the point is an exact equilibrium;
  - a2 > 0 and a1*a2 = a3 exactly, so there is a purely imaginary eigenvalue pair;
  - a3 != 0;
  - transversality: dG/ds != 0 along an explicit one-parameter family of rate constants;
  - the sign of the first Lyapunov coefficient, from Kuznetsov's formula.
- Result: 178 of 178 accepted. The symbolic expressions are exact. Only the final sign of the Lyapunov coefficient is read from a 100-digit evaluation, and the smallest magnitude seen was 1.8e-4, far above the 1e-60 threshold.
- The excluded Lotka class (networks 1311 and 2844) is proved in Phase 1c below.

## Phase 1c: proving the other 14,534 networks never have a nondegenerate Hopf bifurcation (2026-12-07)

Every network that is not one of the 136 now has an exact certificate in `no_hopf_certificates.json`. All 14,534 were accepted by `neg_checker.py`. That checker rebuilds each Jacobian independently, from the mass-action equations at a general positive equilibrium.

Notation: G = a1*a2 - a3. A Hopf point needs a2 > 0 and G = 0 with a nonzero gradient of G. All conditions below hold for every h > 0.

| Certificate type | Networks | Argument |
| --- | --- | --- |
| D: degenerate | 3,817 | det = 0, so a3 is identically 0: there is always a zero eigenvalue, so no equilibrium is nondegenerate |
| C1 | 85 | a2 has no positive coefficient, so a2 <= 0 and no purely imaginary pair exists |
| C2 | 10,175 | G has one-signed coefficients and is not identically 0, so G is never 0 |
| C3 | 17 | G is identically 0, so the real part never crosses zero (no transversality) |
| C4 | 433 | sign*G = a2*L + Q, with L a linear form with nonnegative coefficients and Q having nonnegative coefficients, so G != 0 wherever a2 > 0 |
| C5 | 5 | G is written explicitly as a sum of positive terms and squares (checked as an exact identity) |
| L: Lotka class | 2 (1311, 2844) | The whole Hopf set is h = (t, t/(t+1), 1) up to scaling. `lotka_sym.py` shows symbolically that the first Lyapunov coefficient is identically 0 there (output in `lotka_l1_proof_output.txt`). Scaling h and the flux amounts to a linear change of coordinates plus a time rescaling, which preserves the sign of the coefficient. |

Completeness check: `enum_check.py` re-enumerates all networks with separate code. It confirms that the 136 positive and 14,534 negative certificates together cover exactly the 14,670 networks.

With Phase 1b, this makes the reproduction of Banaji and Boros (2023) a computer-checked proof, up to these standard facts:

- At a positive equilibrium, the Jacobians are exactly N diag(v) Y^T diag(h), because the kernel is one-dimensional and positive.
- The usual definition of a nondegenerate Hopf bifurcation applies: a purely imaginary pair, a3 != 0, transversality, and a first Lyapunov coefficient != 0.

The proofs are in SymPy, not in a proof assistant such as Lean.

## Remaining caveats

- Not yet reproduced: the three-reaction results of Banaji, Boros and Hofbauer.
- Not yet done: a Lean formalization of the checker's logic.

## Files

- `hopf_networks_343.csv`: the 138 networks that pass the eigenvalue tests, with class number and Hopf type.
- `code/`: the scripts above (Python 3, NumPy, SymPy).
