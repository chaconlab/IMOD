#!/bin/bash
# Run the golden-output regression suites against the GCC binaries in bin/.
#
# Usage: tests/golden/run_suites.sh <out_dir> [imod] [imorph] [ilmode]
#   (no suite names = all three)
#
# Each suite runs fixed commands with fixed seeds on the repository's own
# test inputs and leaves its outputs in <out_dir>/<case>/.
R=$(cd "$(dirname "$0")/../.." && pwd); B=$R/bin
[ -n "$1" ] || { echo "Usage: $0 <out_dir> [imod] [imorph] [ilmode]"; exit 2; }
mkdir -p "$1"; O=$(cd "$1" && pwd); shift
[ $# -gt 0 ] || set -- imod imorph ilmode
rc=0
for s in "$@"; do case $s in
imod) T=$R/imod_test; D=$O/imod; mkdir -p $D; cd $D; cp $T/1ab3.pdb $T/funcTSS.txt .
  $B/imode_gcc 1ab3.pdb -o m0 >imode0.out 2>&1 || rc=1
  $B/imode_gcc 1ab3.pdb -P 2 --func funcTSS.txt -o mT >imodeT.out 2>&1 || rc=1
  $B/imove_gcc m0_model.pdb m0_ic.evec m0_mov.pdb 1 >imove.out 2>&1 || rc=1
  $B/imc_gcc m0_model.pdb m0_ic.evec -c 50 --seed 3 -o m0_mc >imc.out 2>&1 || rc=1
  $B/imode_gcc 1ab3.pdb --save_cart -o mC >imodeC.out 2>&1 || rc=1
  $B/imodview_gcc mC_model.pdb mC_cart.evec mC.vmd >imodview.out 2>&1 || rc=1
  # V/W-array path (--convert 1, --mov 1) next to the K-matrix path (--convert 0, --mov 0),
  # CA (-m 0), CA with the is_body1 three-field rule (-m 2) and N,CA,C (-m 3) models. Each *_vw output must equal its *_k twin
  # (same hash in expected.sha256): imode cart. modes, imove movie, imc trajectory.
  D=$O/imodVW; mkdir -p $D; cd $D; cp $T/1ab3.pdb .
  for m in 0 2 3; do
    if [ $m = 3 ]; then X="--hessian 0 --kinetic 0"; else X=""; fi # -m 3 has no fast Hessian/kinetic builders
    $B/imode_gcc 1ab3.pdb -m $m $X --save_cart --convert 0 -o m${m}_k >m${m}_imode_k.out 2>&1 || rc=1
    $B/imode_gcc 1ab3.pdb -m $m $X --save_cart --convert 1 -o m${m}_vw >m${m}_imode_vw.out 2>&1 || rc=1
    $B/imove_gcc 1ab3.pdb m${m}_k_ic.evec m${m}_move_k.pdb 1 -m $m --mov 0 >m${m}_imove_k.out 2>&1 || rc=1
    $B/imove_gcc 1ab3.pdb m${m}_k_ic.evec m${m}_move_vw.pdb 1 -m $m --mov 1 >m${m}_imove_vw.out 2>&1 || rc=1
    $B/imc_gcc 1ab3.pdb m${m}_k_ic.evec -m $m -c 5 --seed 3 --mov 0 -o m${m}_imc_k >m${m}_imc_k.out 2>&1 || rc=1
    $B/imc_gcc 1ab3.pdb m${m}_k_ic.evec -m $m -c 5 --seed 3 --mov 1 -o m${m}_imc_vw >m${m}_imc_vw.out 2>&1 || rc=1
  done ;;
imorph) T=$R/imorph_test
  D=$O/imorphCA; mkdir -p $D; cd $D; cp $T/1oel.pdb $T/1aon.pdb .
  $B/imorph_gcc 1oel.pdb 1aon.pdb -m 0 --seed 7 -i 3000 -o ref >run.out 2>&1 || rc=1
  D=$O/imorphHA; mkdir -p $D; cd $D; cp $T/1oel.pdb $T/1aon.pdb .
  $B/imorph_gcc 1oel.pdb 1aon.pdb --seed 7 -i 1500 -o h >run.out 2>&1 || rc=1 ;;
ilmode) T=$R/ilmode_test; D=$O/ilmode; mkdir -p $D; cd $D; cp $T/3hsz.pdb $T/3ht0.pdb $T/4ake.pdb .
  # README examples with a fixed --seed (ilmode draws a random seed otherwise)
  $B/ilmode_gcc 3hsz.pdb 81 93 --chain A -i 1 -o _mod1F -m 2 -s 0 -a  1 --rmsd 3.0 --drmsd 0.25 --seed 7 >mod1F.out 2>&1 || rc=1
  $B/ilmode_gcc 3hsz.pdb 81 93 --chain A -i 1 -o _mod1B -m 2 -s 0 -a -1 --rmsd 3.0 --drmsd 0.25 --seed 7 >mod1B.out 2>&1 || rc=1
  $B/ilmode_gcc 3hsz.pdb 81 93 --chain A -i 1 -o _allF -m 2 -s 1 -a 1 --rmsd 3.0 --drmsd 0.25 --seed 7 >allF.out 2>&1 || rc=1
  $B/ilmode_gcc 4ake.pdb 109 162 --chain A -i 1 -o _mod1HF -m 2 -a 2 --rmsd 3.0 --drmsd 0.25 --seed 399495214 >4ake.out 2>&1 || rc=1
  $B/ilmode_gcc 3hsz.pdb 81 93 --chain A -t 3ht0.pdb -m 2 --skip_missingatoms -a 1 -i 1 --drmsd 0.25 -x -o _morph --seed 7 >morph.out 2>&1 || rc=1 ;;
*) echo "unknown suite: $s"; exit 2 ;;
esac; done
[ $rc = 0 ] || echo "WARNING: at least one command exited non-zero"
exit $rc
