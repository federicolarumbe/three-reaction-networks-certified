# Referee report: "Open question 2 of BBH has answer no" (task-a-phase3/README.md)

Reviewer: independent fresh-context review, 2026-12-07. My code is in `task-a-phase3/review_code/` (written from scratch; I did not import or rerun the authors' scripts). The original README and code were not modified.

Abbreviations: BBH = Banaji, Boros, Hofbauer, "Oscillations in three-reaction quadratic mass-action systems" (arXiv 2304.02303, Stud. Appl. Math. 2024). AH = Andronov-Hopf. LV = Lotka-Volterra. l1 = first Lyapunov coefficient. (n,m,r) = n species, m reactions, rank r.

## Verdict

**Correct, with fixable gaps.** I found no counterexample and no error that breaks the theorem. Every step that carries weight checks out when I re-derive it independently: the census, the sign identities for the four surviving source sets, the family lemma, and the LV reduction. There are three local misstatements (issues 1 to 3). In each one the stated reason is false or imprecise but the conclusion is still true, and each fix is a sentence or two. The one real dependency is external. Nondegeneracy of the case 9 and case 10 planar parents rests on BBH's supercriticality claim, which BBH verify in a Mathematica notebook, not in the paper text (issue 4). My numerical spot checks agree with BBH.

## What the claim needs, and how it matches the literature

- **The question.** BBH Section 6: "We leave it open whether there are quadratic (3,3,2) networks (with no assumption on the target molecularities) that admit a nondegenerate Andronov-Hopf bifurcation which is not inherited from a smaller network." BBH define "quadratic" as every source having molecularity at most two. The README uses the same definition.
- **Inheritance.** The operation that BBH cite for their (3,3,2) examples is BBH's Ref. [34]: Banaji, Boros, Hofbauer, "Adding species to chemical reaction networks: preserving rank preserves nondegenerate behaviours" (Appl. Math. Comput. 2022). Adding a species while preserving rank preserves nondegenerate AH. Its converse is the README's definition: delete a species s with w_s ≠ 0 (w = the conservation law), which keeps rank 2, and ask whether the planar network has a nondegenerate AH. That matches.
- **Other "smaller networks".** A network with a nondegenerate AH needs rank at least 2 and a positive equilibrium. With two reactions, rank 2 rules out a positive kernel. So every smaller network with a nondegenerate AH is (2,3,2). From there, the only way to reach (3,3,2) is to add one species, so the README's reduction is complete. The README covers this in one line ("Removing a reaction leaves (3,2,2)"). See issue 5.
- **Nondegeneracy.** BBH never define it formally. In use it means l1 ≠ 0 plus transversal crossing; their "vertical AH" (a center at criticality) is the degenerate case. The README uses the same meaning.
- **Candidate test.** All positive equilibria are x = 1/h with rates k = v/x^y. The Jacobian is J = M diag(h), with M = Γ diag(v) Y^T (Γ = stoichiometric matrix, Y = source matrix). Because w^T J = 0, the eigenvalues on a class are the roots of λ² − tr(J) λ + σ2(J). So an AH needs tr J = 0 and σ2 > 0. This is correct.

## Step-by-step check

| Step | Status | How I checked |
|---|---|---|
| Census: 54 source multisets up to relabeling, 4 survive L1-L3 | Confirmed | `census.py` (own enumeration; repeated sources allowed) gives 54 classes and exactly {Z,2Z,X+Y}, {Z,2Y,X+Y}, {2Z,Y+Z,X+Y}, {2Z,Y+Z,2X} |
| L1 (species in every source: time rescaling gives an affine system, so a center) | Correct | by hand |
| L2 (species in no source) | Correct | by hand; when w_s = 0, the other two species lie on a line, so there is no periodic orbit |
| L3 | Conclusion correct, one claim false | issue 1 |
| T1 {Z,2Z,X+Y}: m_Z ≡ 0, no AH | Correct; argument imprecise | `t2t3b.py`; issue 3. Exhaustive, targets up to 16: 40,362 networks, 0 AH candidates |
| T2 {Z,2Y,X+Y}: F ≤ 0 | Confirmed | `t2t3b.py`: F − (3/2) g_ZY v_3 · m_Z = −2 v1 v2 v3 (g·g + g·g·g) with every g ≥ 0, so F ≤ 0 once m_Z ≤ 0 |
| T3 {2X,Y+Z,2Z}: F ≤ 0 | Confirmed | same, with F − 3 g v · m_X = −4 v1 v2 v3 (sum of nonnegative products) |
| The "Cauchy-Schwarz" bound | Correct (misnamed) | issue 6 |
| Family lemma, case d_X<0, d_Y<0 | Confirmed | `fam.py`: I eliminated v3 through the Y kernel equation (b3 = −1), not the authors' route. With a3 ≥ 0, all 7 monomials of F have nonpositive coefficients |
| Family lemma, case d_X = 0 | Confirmed | `fam2.py`: on {tr = 0}, σ2 = (m_X part < 0) + a3 v1 h_X h_Z (b1 d_Z − c1 v3), as claimed; the kernel chain then forces a3 = −1, c2 = −1, c3 = 0 |
| LV reduction in that subcase | Confirmed | `fam2.py`: ẋ = x(a2 k2 z − k3 y), ż = z(c1 k1 z − k2 x), with y affine in (x,z) on a class (w ∝ (c1, −c1, b1), so w_Y ≠ 0). A planar quadratic LV system with a trace-zero interior equilibrium has a center (Dulac function x^α y^β) |
| Planar {2X,X,Y}: det > 0 forces trace < 0 | Correct | by hand |
| Planar {2Y,Y,2X}: no AH | Conclusion correct, one claim false | issue 2 |
| Parents are BBH case 9 ({2X,X+Y,Y}) and case 10 ({2X,X+Y,0}) | Labels match BBH Theorem 3 | relabelings checked |
| Case 9 and 10 AH are supercritical | Cited from BBH (notebook) | issue 4; numerical spot check below |

## Counterexample search (my own code)

- **Random search over all source sets.** `search.py` samples rows of Γ directly with a positive kernel, so most samples are valid networks. It uses exact rational tests for AH candidates and for inheritance. At maximum target molecularity 8, 15, 30 and 60 (2 million draws each) it found 370,000 valid networks and 10,800 AH candidates. Of these, 492 are not inherited, and every one has source set {2Z, Y+Z, X+Y}.
- **Exhaustive search, all 54 source sets, targets up to 9** (`exh_all.py`): 226,283 networks, 1,391 candidates, 49 not inherited. All 49 are in the LV subfamily of {2Z, Y+Z, X+Y}. Source sets covered by L1 give no non-inherited candidates.
- **Exhaustive search, the 4 survivors, targets up to 16** (`exh.py`):
  - T1: 40,362 networks, 0 candidates.
  - T2: 36,450 networks, 592 candidates, all inherited.
  - T3: 55,450 networks, 594 candidates, all inherited.
  - {2Z,Y+Z,X+Y}: 63,173 networks, 4,198 candidates, 233 not inherited. All 233 are in the LV subfamily (Γ column for X+Y is (−1,−1,0), Z change in Y+Z is −1, Y change in 2Z is 0), exactly as the family lemma predicts.
- **l1 at non-inherited candidates.** I computed l1 with my own implementation of Kuznetsov's formula: exact rational derivatives on the reduced planar field, evaluated at 40 digits. Across 80 random non-inherited candidates (targets up to 60) plus exhaustive ones, |l1| ≤ 4e-14 every time, which is numerically zero. Generic AH points give |l1| between 0.5 and 1e10. So these are centers, as claimed.
- **Spot check of BBH supercriticality** (`planar_l1.py`): 3,215 random case 9 AH points and 277 random case 10 AH points, targets up to 20. l1 < 0 at every one.
- An exhaustive run of the survivors at targets up to 24 did not finish within about 28 minutes and was stopped. The random search above already covers targets up to 60.

## Issues

1. **L3, "Equality makes i's row of Γ zero" (minor; conclusion holds).** This is false when species i appears in two or more sources. Counterexample: sources X+Y, X+Z, 2Z with reactions X+Y → 2X, X+Z → 2Z, 2Z → Y+Z, and v = (3,3,3). Then d_X = 0, but X's row (1, −1, 0) is not zero. It is true when i appears in only one source, which is all the four survivors use. Fix: restrict the catalyst remark to single-source species, and state why "all d_i ≤ 0" is enough. tr = 0 then forces d ≡ 0, so the trace is identically 0 at every equilibrium for every rate constant. The eigenvalues on each class are then ±iω or real and can never cross, so there is no AH at all. Such networks exist: my exhaustive run at targets up to 9 found 10,396.
2. **Planar {2Y,Y,2X}, "If p3 < 0, det > 0 is impossible" (minor; conclusion holds).** This is false. Take p1 = 0, q3 = 0, p3 = −1, q1 = −1 with w = (1,1,1). Then det x0 y0 = 2 > 0, and the diagonal is (−2, −1). Correct argument: d_X = 2 p3 w3 ≤ 0 always. An AH needs d_X d_Y < 0, so p3 < 0 and q1 w1 > q3 w3 ≥ 0, which gives q1 > 0. But then det ∝ p3 q1 − p1 q3 < 0.
3. **T1 wording (minor).** "An AH would need m_X > 0 with d_Y < 0 … exactly AH in a planar parent" is imprecise. What the argument needs, and what the planar lemma for {2X,X,Y} actually proves, is the stronger statement "det > 0 implies both diagonal entries < 0". Then m_X > 0 or m_Y > 0 forces d_Z < 0. Together with d_X, d_Y ≤ 0, this gives tr < 0, so T1 has no AH candidate at all. T2 and T3 use "never has AH" in the right form, because there d_Y > 0 (or d_Z > 0) is already given.
4. **Dependence on BBH's supercriticality for cases 9 and 10 (moderate; external dependency, not an error).** Every irreducible route ends in "BBH show the AH is supercritical". BBH state this for the whole case, but the l1 sign is verified in their Mathematica notebook, not in the paper. The proof also implicitly uses that a planar candidate (det > 0, opposite diagonal signs) satisfies BBH's AH conditions, with transversality automatic because trace is linear in h. My 3,492 spot checks agree. For a self-contained certificate, re-derive the sign of l1 symbolically for cases 9 and 10 in the project's own exact pipeline, the way Phase 1 did for the Lotka network.
5. **Inheritance scaffolding not spelled out (minor).** Add three sentences:
   - Cite BBH Ref. [34] as the source of the inheritance theorem.
   - Explain why no smaller network other than (2,3,2) can be a parent.
   - Note that m_s > 0 already forces w_s ≠ 0, and makes the deleted network a genuine (2,3,2) network with a positive kernel: no trivial or duplicated reaction can appear, since that would drop the rank or destroy the positive kernel.
6. **"Cauchy-Schwarz" (cosmetic).** The bound (|m_A|/h_A + |m_B|/h_B)(|d_A| h_A + |d_B| h_B) ≥ |m_A d_A| + |m_B d_B| comes from expanding the product and dropping two nonnegative cross terms. It is not Cauchy-Schwarz. It is correct as used.
7. **Housekeeping (cosmetic).** The "Earlier status note" section still lists items as "Not yet proved" that the theorem now covers; mark it superseded or delete it. The T = 5 row of the table reads "(not recorded)".

## Bottom line

The proof establishes that every nondegenerate AH in a quadratic (3,3,2) mass-action network is inherited from a (2,3,2) network, conditional on BBH's published supercriticality of cases 9 and 10. Issues 1 to 3 should be fixed before the result is written up, but none changes a conclusion. I would accept it after those edits, and would recommend an in-house symbolic check of the case 9 and 10 l1 sign (issue 4) before calling the result fully certified.

Sources: [BBH, arXiv 2304.02303](https://arxiv.org/abs/2304.02303); [BBH, PMC full text](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10953466/).
