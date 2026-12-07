# Task A, Phase 3: BBH open question 2, quadratic (3,3,2) networks

Question (Banaji, Boros, Hofbauer, Stud. Appl. Math. 2024, Section 6): are there quadratic (3,3,2) networks (3 species, 3 reactions, rank 2, sources of molecularity at most 2, targets unrestricted) with a nondegenerate Andronov-Hopf (AH) bifurcation that is not inherited from a smaller network?

"Inherited" here means: deleting a species s with w_s != 0 (w = the conservation law) keeps rank 2, and if that planar (2,3,2) network has a nondegenerate AH, the (3,3,2) network inherits it. Removing a reaction leaves (3,2,2), which has no positive equilibrium.

## Method (code/enum332fast.py)
- Enumerate all such networks with targets of molecularity at most T, rank 2, positive kernel v.
- With M = Gamma diag(v) Y^T, every positive point is an equilibrium for suitable rates and J = M diag(h), h = 1/x. A rank-2 Jacobian has an AH candidate iff some h > 0 gives tr J = sum M_ii h_i = 0 and sigma2(J) > 0 (exact rational test on the segment {tr = 0} of the simplex).
- Inheritance: the planar network after deleting s has M' = the principal 2x2 submatrix of M without s; it has AH iff det M' > 0 and M'_11 M'_22 < 0.
- Nondegeneracy (code/l1check.py): reduce to the conservation class, take exact rational points on the Hopf set, compute the first Lyapunov coefficient (Guckenheimer-Holmes formula, code/l1.py).

## Results so far

| Max target molecularity T | rank 2, positive kernel | AH candidates | not inherited | classes up to species relabeling | nondegenerate |
|---|---|---|---|---|---|
| 3 | 20,553 | 6 | 6 | 1 | 0 |
| 4 | 55,128 | 78 | 18 | 3 | 0 |
| 5 | not recorded | 414 | 48 | 8 | 0 |
| 6 | 205,785 | 996 | 84 | 14 | 0 |
| 7 | 337,242 | 2,364 | 138 | 23 | 0 |

Every non-inherited candidate has the same sources, {2Z, A+Z, A+B} with {A,B} = {X,Y}, reaction A+B -> 0, and a zero diagonal entry of M. After eliminating one species through the conservation law, the system becomes a planar quadratic Lotka-Volterra (Kolmogorov) system. Such systems never have limit cycles, and their AH points are centers: first Lyapunov coefficient identically 0 (checked exactly; e.g. code/net1.py for 2Z -> 3Z, Y+Z -> X+2Y, X+Y -> 0).

So up to targets of 7 molecules, every nondegenerate AH in a quadratic (3,3,2) network is inherited. Conjecture: this holds for all targets.

## Refined inheritance check (code/inhcheck.py, output inh6.out)

Inheritance needs the smaller network's AH to be nondegenerate too. For every candidate marked inherited up to T = 6, I computed the planar parent's first Lyapunov coefficient. 33 classes have only degenerate parents: every one has a species common to all three sources, so it is orbitally equivalent to an affine linear system. Its own first Lyapunov coefficient is 0. So the refined count of nondegenerate non-inherited examples up to T = 6 is still 0.

## Theorem for the only source family that produces candidates (code/family_lemma.py)

**Lemma.** Let a quadratic (3,3,2) network have sources {2Z, X+Z, X+Y}, or any relabeling of these. If it has a nondegenerate AH bifurcation, the bifurcation is inherited from the planar case-9 network obtained by deleting Y.

Proof sketch. Write the reaction vectors as g1 = (a1,b1,c1) from 2Z, g2 = (a2,b2,c2) from X+Z, g3 = (a3,b3,c3) from X+Y, with positive kernel v. The targets force a1, b1, b2, c3 >= 0, a2, c2, a3, b3 >= -1 and c1 >= -2.
- All three sources have molecularity 2, so M = Gamma diag(v) S has rows summing to zero.
- The diagonal is d_X = -v1 a1 <= 0, d_Y = v3 b3 <= 0 and d_Z = v1 c1 - v3 c3. A trace zero at positive h needs d_Z > 0, hence c1 > 0.
- The principal minors are m_X = v1 v3 (b3 c1 - b1 c3), m_Y = v1 v3 (a1 c3 - a3 c1) and m_Z = -v1 v3 (a1 b3 - a3 b1).

Cases:
- **d_Y = 0.** Then Y is constant (a catalyst) and the network is a planar network with rescaled rates.
- **d_X < 0 and d_Y < 0.**
  - Deleting X never gives AH, since m_X < 0.
  - Not inheriting via Y needs m_Y <= 0, hence a3 >= 0.
  - AH needs m_Z d_Z > |m_X d_X| + |m_Y d_Y|. This difference equals Q = -b1 v1 a1 c3 - a3 c1 (v3 - v1 b1) - b1 a3 v3 c3.
  - The Y kernel equation gives v3 >= v1 b1, so Q <= 0. No AH.
- **d_X = 0 (a1 = 0), d_Y < 0.**
  - AH needs a3 (b1 d_Z - c1 v3) > 0. Since b1 d_Z - c1 v3 <= 0, this forces a3 = -1, hence a2 >= 1 and v3 = a2 v2.
  - The Z kernel equation gives c2 = -1 and v2 = v1 c1 + v3 c3. Then c3 >= 1 would give v3 >= v1 c1 + v3, which is impossible, so c3 = 0.
  - Eliminating Y through the conservation law (w_Y = a2 c1 != 0) gives a planar quadratic Lotka-Volterra system in (X, Z). Such a system has no limit cycles, and its AH points are centers.

So every nondegenerate AH in this family comes from deleting Y. That planar network has sources {2Z, X+Z, X}, which is case 9 up to relabeling, where BBH show the AH is supercritical, hence nondegenerate.

## Theorem: open question 2 has answer no

**Theorem.** Let a quadratic (3,3,2) network, with any targets, admit a nondegenerate Andronov-Hopf bifurcation. Then the bifurcation is inherited: deleting a suitable species keeps rank 2 and leaves a planar three-reaction network with a nondegenerate AH bifurcation. In the irreducible cases that planar network is of case 9 or case 10.

Notation:
- b_k = v_k g_k, so the kernel equations read sum_k b_ki = 0 for each species i.
- M = Gamma diag(v) S, with diagonal d_i = sum_k b_ki y_ki.
- m_s is the principal 2x2 minor of M without species s.
- An AH candidate needs h > 0 with tr J = sum d_i h_i = 0 and sigma2 = sum_s m_s prod_{i != s} h_i > 0. Deleting species s gives a planar network whose M is the minor without s. That network has AH iff m_s > 0 and the other two diagonal entries have opposite signs.

**General lemmas.**
- L1 (a species in every source). Dividing the vector field by that species' concentration, a positive time change, leaves sources of molecularity at most 1. The system becomes affine on each class, so any AH point is a center, not nondegenerate.
- L2 (a species in no source). The other two species evolve exactly as the planar network with that species deleted.
  - If that species has a nonzero coefficient in the conservation law, the reduced dynamics are the planar dynamics, so the Hopf bifurcation is inherited exactly.
  - Otherwise the other two species are tied by their own conservation law, their dynamics are one-dimensional, and there is no periodic orbit.
- L3 (sign of the diagonal). If every source containing species i has the same multiplicity m, then d_i = -m * sum over sources without i of b_ki <= 0.
  - If all d_i <= 0, an AH needs tr = 0 at some h > 0, which forces d = 0. Then the trace vanishes at every equilibrium for every rate constant, eigenvalues can never cross the imaginary axis, and there is no AH.
  - So some species must appear as 2A in one source and once in another.
  - When species i appears in only one source, d_i = 0 also forces every b_ki = 0, so i's row of Gamma is zero: i is a constant catalyst and the dynamics are those of a planar network with rescaled rates. (This catalyst remark needs i in a single source; reviewer's counterexample otherwise.)

**Census** (code/closing_proof.py). Of the 54 source sets up to relabeling, only 4 survive L1-L3: {Z, 2Z, X+Y}, {Z, 2Y, X+Y}, {2Z, Y+Z, X+Y} and {2Z, Y+Z, 2X}.

**The four survivors.** In T1, T2 and T3, two species occur in a single source each, so their diagonal entries are <= 0 and vanish only in the catalyst case. The family lemma above handles {2Z, Y+Z, X+Y}.
- {2Z, Y+Z, X+Y}: the family lemma above.
- {Z, 2Z, X+Y} (T1): m_Z = 0, so sigma2 = h_Z (m_X h_Y + m_Y h_X), and an AH needs m_X > 0 or m_Y > 0. The minor without X is the M of the planar network with sources {Z, 2Z, Y}, a {2X, X, Y}-type network. The lemma below shows that its det > 0 forces both of its diagonal entries to be negative. So m_X > 0 gives d_Z < 0, and likewise for m_Y. Together with d_X, d_Y <= 0 this makes tr < 0, so T1 has no AH candidate at all.
- {Z, 2Y, X+Y} (T2):
  - Only d_Y can be positive, which needs g6 = -1.
  - With d_X, d_Z < 0, a non-inherited AH needs m_X, m_Z <= 0 and F = m_Y d_Y - m_X d_X - m_Z d_Z > 0.
  - But F = v1 v3 (3 g9 m_Z/(2 v1) - 2 g1 g8 v2 - 2 g2 g4 g9 v2) <= 0.
  - The routes that remain: deleting Z gives the case 10 parent {0, 2Y, X+Y}, while deleting X gives {Z, 2Y, Y}, which never has AH.
- {2X, Y+Z, 2Z} (T3):
  - Only d_Z can be positive, which needs g8 = -1.
  - A non-inherited AH needs m_X, m_Y <= 0 and F = m_Z d_Z - m_X d_X - m_Y d_Y > 0.
  - But F = 2 v1 v2 (3 g2 m_X/(2 v1) - 2 g2 g6 g7 v3 - 2 g3 g4 v3) <= 0.
  - The routes that remain: deleting X gives the case 10 parent {0, Y+Z, 2Z}, while deleting Y gives {2X, Z, 2Z}, which never has AH.

In each case the necessary condition F > 0 follows from (|m_A|/h_A + |m_B|/h_B)(|d_A| h_A + |d_B| h_B) >= |m_A d_A| + |m_B d_B|: expand the product and drop the two nonnegative cross terms.

Case 10 parents are nondegenerate on these routes. In T2, m_Z > 0 forces g4 > 0, which is the parent's c3 > 0. In T3, m_X > 0 forces g7 > 0. When that entry is 0, the minor is <= 0 and the F argument rules out any AH, so the parent never has c3 = 0 (see below). code/deg10.py finds no AH candidates in that subfamily, as expected.

**Planar parents without AH.**
- Sources {2X, X, Y}: tr x0 y0 = y0 (p1 w1 - p3 w3) + q3 w3 x0 and det x0 y0 = w1 w3 (p1 q3 - p3 q1).
  - det > 0 forces p1 q3 > 0.
  - p1, q3 > 0 is impossible by the Y kernel equation, since q1, q2 >= 0.
  - With p1, q3 < 0 the trace is negative.
- Sources {2Y, Y, 2X}: tr x0 y0 = 2 p3 w3 y0 + x0 (q1 w1 - q3 w3) and det x0 y0 = -2 w1 w3 (p1 q3 - p3 q1).
  - The X diagonal entry 2 p3 w3 is <= 0, since the X kernel equation forces p3 <= 0.
  - An AH needs opposite diagonal signs, so p3 < 0 and q1 w1 > q3 w3 >= 0, hence q1 > 0.
  - Then det x0 y0 = 2 w1 w3 (p3 q1 - p1 q3) < 0, so there is no AH. (This replaces a false step in the first version, found by the reviewer.)

**Inheritance scaffolding.**
- Inheritance theorem: Banaji, Boros, Hofbauer, "Adding species to chemical reaction networks: preserving rank preserves nondegenerate behaviours", Appl. Math. Comput. 2022 (BBH's Ref. [34]).
- A nondegenerate AH needs rank at least 2 and a positive equilibrium, and two reactions of rank 2 have no positive kernel. So every smaller parent is (2,3,2), reached from (3,3,2) by adding one species.
- m_s > 0 forces w_s != 0, and the deleted network is then a genuine (2,3,2) network with the same positive kernel.

**Nondegeneracy of the parents, checked here** (code/planar_l1_certificate.py, output planar_l1_certificate_output.txt). Phase 2's case split shows that the planar case 9 and 10 networks with an AH point are exactly four families. For each, the first Lyapunov coefficient l1 at the Hopf point is computed exactly, parametrized by the equilibrium coordinate s or a, using the Guckenheimer-Holmes formula. Every case 9 family has l1 < 0, and case 10 has l1 < 0 whenever c3 > 0, which our routes guarantee.

| Family | Defining conditions | l1 at the Hopf point | Why l1 < 0 |
|---|---|---|---|
| 9(a) | c2 = d2 = -1, d3 < c3, u* = s > 2 c3 | -c1 [(c3 - d3) s^2 + c3 d3 (3s - 4 c3)] / (8 s (s - d3)) | The bracket is positive: if d3 >= 0 both terms are positive; if d3 < 0 it is a quadratic in s with discriminant c3^2 abs(d3)(-7 abs(d3) - 16 c3) < 0 |
| 9(b) | c2 = -1, d2 = 0, d3 = -1, c1 > c3 d1 | -c1 (s^2 - 3 c3 s + 4 c3^2) / (8 s) | The quadratic in s has discriminant -7 c3^2 <= 0 |
| 9(c) | c3 = 0, c2 = -1, d2 = delta >= 1, d3 = -1 | c1 s / (8 (delta s - 1)) | The equilibrium has delta s < 1 |
| 10 | c2 = d2 = -1, a^2 = (c3-d3)/(d1-c1), c1 a^2 > c3 | -c3 / (4a) | Negative when c3 > 0 |

When c3 = 0 in case 10, dividing by u gives divergence c1 - r, which is identically 0 at the Hopf value: a vertical (degenerate) Hopf bifurcation.

Transversality holds because the trace at the equilibrium is affine in r, with nonzero slope J22/r.

So every nondegenerate AH in a quadratic (3,3,2) network comes from a case 9 or case 10 planar network, or is a planar network with a catalyst or product species. The parents' nondegeneracy is checked here exactly, not taken from BBH's notebook. The answer to BBH's open question 2 is no.

An independent fresh-context review (review.md, code in review_code/) found the proof correct with fixable gaps. Its issues 1 to 3 (L3, the {2Y,Y,2X} step, T1 wording) and 5 to 7 are fixed above. Its issue 4 is addressed by the table above.

Computational cross-checks: the exhaustive screens to target molecularity 7 and the refined check to 6 (above) agree.
