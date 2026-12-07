#!/usr/bin/env bash
# Re-runs the fast exact (SymPy) checks behind both notes and compares each
# output with the saved copy in this repository. Takes under a minute.
set -u
cd "$(dirname "$0")"
pass=0; fail=0
check () {  # check <dir> <script> <saved output> [args...]
  local dir=$1 script=$2 saved=$3; shift 3
  local out; out=$(cd "$dir" && python3 "code/$script" "$@" 2>&1)
  if [ "$out" == "$(cat "$dir/$saved")" ]; then
    echo "PASS  $dir/code/$script $*"; pass=$((pass+1))
  else
    echo "FAIL  $dir/code/$script $*  (output differs from $dir/$saved)"; fail=$((fail+1))
  fi
}
# Note 1: no limit cycles without Hopf in cases 9 and 10
check task-a-phase2 general_proofs.py   general_proofs_output.txt
check task-a-phase2 dulac_proof.py      dulac_proof_output.txt
check task-a-phase2 family_proofs.py    family_proofs_output.txt
check task-a-phase2 structural.py       structural_output_11.txt 11
check task-a-phase2 check181.py         check181.out
# Note 2: Hopf bifurcations in quadratic (3,3,2) networks are inherited
check task-a-phase3 closing_proof.py          closing_proof_output.txt
check task-a-phase3 family_lemma.py           family_lemma_output.txt
check task-a-phase3 planar_l1_certificate.py  planar_l1_certificate_output.txt
find . -name __pycache__ -type d -prune -exec rm -rf {} +
echo "passed $pass, failed $fail"
[ "$fail" -eq 0 ]
