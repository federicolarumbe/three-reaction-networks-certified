# Certified small-network results for three-reaction mass-action systems

Code, certificates and saved outputs behind two short notes on open questions from
Banaji, Boros and Hofbauer (BBH), "Oscillations in three-reaction quadratic mass-action
systems", Stud. Appl. Math. 2024 ([arXiv:2304.02303](https://arxiv.org/abs/2304.02303)), Section 6:

| Note | Claim | Folder |
| --- | --- | --- |
| `notes/no-limit-cycles-cases-9-10.pdf` | In BBH's cases 9 and 10 (sources {2X, X+Y, Y} or {2X, X+Y, 0}, targets of any size), a network with no Andronov-Hopf bifurcation has no periodic orbit for any rate constants. | `task-a-phase2/` |
| `notes/hopf-332-inherited.pdf` | Every nondegenerate Andronov-Hopf bifurcation in a quadratic (3,3,2) network is inherited from a planar (2,3,2) network. This answers BBH's open question 2: no non-inherited example exists. | `task-a-phase3/` |

`task-a-phase1/` is an earlier, independent warm-up: an exact, certificate-based reproduction
of every count in Banaji and Boros, "The smallest bimolecular mass action reaction networks
admitting Andronov-Hopf bifurcation", Nonlinearity 2023 ([arXiv:2207.04971](https://arxiv.org/abs/2207.04971)).

**Provenance.** The proofs, code and certificates were produced by an AI agent (Claude, by
Anthropic) working for Federico Larumbe. The (3,3,2) proof was then checked by a separate,
fresh-context AI review, which wrote its own code (`task-a-phase3/review.md`,
`task-a-phase3/review_code/`). Nothing here has been peer reviewed or formalized in a proof
assistant. The scripts are working research code, kept close to how they were run.

Acronyms: AH = Andronov-Hopf bifurcation. BBH = Banaji, Boros and Hofbauer. (n,m,r) = n species,
m reactions, stoichiometric rank r. l1 = first Lyapunov coefficient. LV = Lotka-Volterra.
CAD = cylindrical algebraic decomposition. SOS = sum of squares. LP = linear programming.

## Setup

```
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
./run_quick_checks.sh        # 8 exact checks behind both notes, about 20 seconds
```

`run_quick_checks.sh` re-runs each script and compares its output with the saved copy in
the repository. Tested on Linux with Python 3.13, SymPy 1.14.0, NumPy 2.5.3, SciPy 1.18.1.

Every command below is run from inside the named folder, for example
`cd task-a-phase2 && python3 code/general_proofs.py`. Times are wall-clock on one core of a
4-core cloud machine.

## Note 1: no limit cycles without Hopf in cases 9 and 10 (`task-a-phase2/`)

| Claim in the note | Command | Saved output | Time |
| --- | --- | --- | --- |
| Section 2-3: the divergence identities for R1, R2, T9 and T10 and every Jacobian formula in the case split, with symbolic coefficients and r | `python3 code/general_proofs.py` | `general_proofs_output.txt` | 1 s |
| Section 5: the case split covers every non-saddle, non-Hopf network with targets of at most 11 molecules (0 uncovered; R1 8,351, T9 484, T10 465, FB 355) | `python3 code/structural.py 11` | `structural_output_11.txt` | 3 s |
| BBH's named example 2X -> 3X+2Y, X+Y -> 0, Y -> X+Y has no periodic orbit (first, separate proof) | `python3 code/dulac_proof.py` | `dulac_proof_output.txt` | 1 s |
| Families A and B (Dulac functions with r-dependent exponents); family B is the rule FB | `python3 code/family_proofs.py` | `family_proofs_output.txt` | 1 s |
| The 29 family A/B networks with targets of at most 5 molecules, re-derived from their own equations | `python3 code/check28.py` | writes `cases9_10_targets_le5.rechecked.json` | 2 s |
| Independent per-network certificates for all 181 networks left over at target molecularity 8, with an exact CAD sign test; includes the canard-type network of Section 4 | `python3 code/check181.py` | `check181.out` (`verified 181 of 181`) | 3 s |
| Numerical backward-time cycle search over those 181 networks (0 flagged) | `python3 code/cyc181.py` | `cyc181.json` | minutes |

Data: `cases9_10_targets_le5.json` (all 1,166 networks with targets of at most 5 molecules
and their status), `left_8.json` (the 181 leftovers), `cert181.json` (their certificates).
The enumeration and search scripts (`enum910.py`, `dulac910.py`, `big_enum.py`, `age.py`,
`sdp2.py`, `ranges.py`, `tight.py`, `g2search.py`, `feas.py`, `cyc_search.py`) found the
certificates; the checkers above do not depend on them. `LAB_NOTES.md` is the full working log.

## Note 2: Hopf bifurcations in quadratic (3,3,2) networks are inherited (`task-a-phase3/`)

| Claim in the note | Command | Saved output | Time |
| --- | --- | --- | --- |
| Section 2-3: census (54 source sets, 4 survive L1-L3), m_Z = 0 for T1, the identities for F in T2 and T3, and the {2X,X,Y} and {2Y,Y,2X} planar lemmas | `python3 code/closing_proof.py` | `closing_proof_output.txt` | 1 s |
| Section 3: the family lemma for {2Z, Y+Z, X+Y}, including the LV reduction | `python3 code/family_lemma.py` | `family_lemma_output.txt` | 1 s |
| Section 4: exact l1 of the four case 9 and case 10 AH families (Guckenheimer-Holmes formula) | `python3 code/planar_l1_certificate.py` | `planar_l1_certificate_output.txt` | 9 s |
| Section 5: exhaustive screen of all quadratic (3,3,2) networks with targets of at most T molecules (T = 6: 205,785 networks, 996 AH candidates, 84 not inherited) | `python3 code/enum332fast.py 6` (or 7) | `T6.out`, `T7.out`; writes `hopf332_T6.json` | 2 min (T = 6), 4 min (T = 7) |
| Section 5: refined check that inherited candidates have a nondegenerate parent (needs `hopf332_T6.json` from the line above) | `python3 code/inhcheck.py hopf332_T6.json` | `inh6.out` | 35 s |
| Non-inherited classes at T = 7 | (from `enum332fast.py 7`) | `noninh_T7_classes.json` | |

Independent review (`review.md`; its code is in `review_code/`, written from scratch and
sharing nothing with `code/`). Run from `task-a-phase3/`:

| Review check | Command | Time |
| --- | --- | --- |
| Census of the 54 source sets | `python3 review_code/census.py` | 1 s |
| T1, T2, T3 sign identities | `python3 review_code/t2t3b.py` | 1 s |
| Family lemma, both cases, and the LV reduction | `python3 review_code/fam.py`, `python3 review_code/fam2.py` | 1 s each |
| The {2Y,Y,2X} planar lemma | `python3 review_code/planar.py` | 1 s |
| Random and exhaustive searches (`search.py`, `exh.py`, `exh_all.py`) and the l1 spot checks (`planar_l1.py`, `l1rand.py`) | see the argument lists at the top of each script and `review.md` | minutes to hours |

## Phase 1: exact reproduction of Banaji and Boros 2023 (`task-a-phase1/`)

| Claim | Command | Output | Time |
| --- | --- | --- | --- |
| 178 certificates for the 136 networks with a nondegenerate AH (57 supercritical, 54 subcritical, 25 both, by class) | `python3 code/checker.py hopf_certificates.json 0 136` | prints OK/FAIL per certificate; writes `check_0.json` | hours: the 6 certificates with a square root take up to about 40 minutes each; split the range across processes |
| 14,534 certificates that no other network has a nondegenerate AH | `python3 code/neg_checker.py no_hopf_certificates.json 0 14534` | `checked 14534 failed []` | 3 min |
| The 136 + 14,534 certificates cover exactly the 14,670 networks, by separate re-enumeration | `python3 code/enum_check.py` | `equal sets True` | 3 min |
| The Lotka class (networks 1311, 2844) has l1 identically 0 | `python3 code/enumerate_nets.py` then `python3 code/lotka_sym.py 1311 2844` | `lotka_l1_proof_output.txt` | 1 min |

`hopf_networks_343.csv` lists the 138 networks that pass the eigenvalue tests. `LAB_NOTES.md`
describes the search scripts (`sweep3.py`, `lyap.py`, `gen_cert.py`, `dyneq.py` and others),
which need intermediate pickles that are not shipped; the checkers above need only the JSON
certificates.

## Changes from the working copies

The scripts are as they were run, except for these edits so they run from a fresh checkout:

- Absolute paths replaced by paths relative to the folder (`task-a-phase1/code/enum_check.py`,
  `task-a-phase2/code/check28.py`). `enum_check.py` now reads `no_hopf_certificates.json`, the
  shipped name of its input.
- `task-a-phase2/code/check28.py` now also re-checks networks already marked as settled by
  families A or B, and writes to a new file instead of overwriting its input. Before this
  change, a second run checked nothing.
- `task-a-phase3/code/enum332fast.py`, `deg10.py` and `randint.py` load `enum332.py` from
  their own folder, so they can run from any directory.
- `task-a-phase2/check181.out` was regenerated. The saved copy came from a run before the
  final Lienard check was fixed and read `verified 180 of 181`; the current code gives
  `verified 181 of 181`, which is what the note states.
- Each folder's `README.md` was renamed `LAB_NOTES.md`.

## License

The code is released under the MIT License (see `LICENSE`). The notes in `notes/`, the
certificates and the data files are released under the Creative Commons Attribution 4.0
International License (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/).

## How to cite

Please cite the repository, https://github.com/federicolarumbe/three-reaction-networks-certified,
and the relevant note in `notes/`.
