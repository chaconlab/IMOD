# Golden-output regression test

Fixed-seed runs of every documented tool, compared by SHA-256 against
`expected.sha256`. The `imodfit` suite lives in the iMODFIT repository and
the `nmacm` case in the NMA repository: of the 61 hashes the merged repository checked before the
split, 47 stayed here, 10 went to iMODFIT and 4 to NMA. This repository added the `imodVW` suite
(56 outputs) on 2026-12-30, so `expected.sha256` now holds 103.

```
cmake -S . -B build && cmake --build build -j
tests/golden/check.sh                 # all suites, temporary work dir
tests/golden/check.sh /tmp/g imorph   # one suite, chosen work dir
```

| Suite | Runs | Outputs checked |
|---|---|---|
| `imod` | `imode` (default, `-P 2 --func`, `--save_cart`), `imove`, `imc`, `imodview` on `imod_test/1ab3.pdb` | 19 |
| `imodVW` | V/W-array path next to the K-matrix path, CA (`-m 0`), CA with the is_body1 three-field rule (`-m 2`) and N,CA,C (`-m 3`) models: `imode --save_cart --convert 0\|1`, `imove --mov 0\|1`, `imc --mov 0\|1` (fixed seed). Each `_vw` movie and trajectory must have the same hash as its `_k` twin | 56 |
| `imorph` | `imorph` 1oel to 1aon, CA model (`-m 0`) and default heavy-atom model | 8 |
| `ilmode` | `ilmode` README examples on `ilmode_test/` (loop 81-93 of 3hsz forward, backward and all modes; loop 109-162 of 4ake; 3hsz to 3ht0 loop morph), each with a fixed `--seed` | 20 |

`imove --mov 2` for `-m 3` differs from `--mov 0` by up to 1.18 A, because it uses the rotation method
instead of the Jacobian method (reported by the author of the fixes, not investigated); it is not in the suite.

Before hashing, `hash_outputs.sh` removes text that changes between runs:
wall-clock timings (including `ilmode`'s "Processed in" line), absolute
paths, and the random seed that `imode` records in its `.log` file. Everything else (models, eigenvectors, trajectories,
scores, console output) must match exactly.

## Where the expected hashes come from

They were generated from the GCC builds of the repositories that were
merged here, before the merge:

- `imod`: IMOD `refactor` branch (2026-12-03).
- `imorph`: IMODFIT `refactor` branch (as of the iMORPH merge, 2026-12-03).
- `ilmode`: ilmode `cmake` branch (2026-12-04), built with its own copies of
  the libraries. The merged build, which uses this repository's `libnma`,
  `libpdb` and `cmdl` (they differ from ilmode's only in printf formats,
  memory-release fixes and the hydrogen atom-name width), gives the same
  20 hashes.

The standalone IMORPH repository (as created from iMOD on 2026-12-02) reproduces the `imorph`
heavy-atom case exactly. Its CA case differs because it predates the fix
that gives the CA-model pose refinement its own weight profile
(`prof_wrmsd2` in `nmafit.cpp`, now in chaconlib's `apps/nmafit/`); the final RMSD moves from
7.05 to 6.96 Å.

## Scope

The hashes hold for the `*_gcc` binaries (GCC 13, reference BLAS/LAPACK,
ARPACK, FFTW3, x86-64). Other compilers, flags or math libraries (for
example the icpx/MKL builds) change floating-point results, so they need
their own manifest: run the suites, inspect the outputs, then regenerate it
with `hash_outputs.sh <out_dir> | LC_ALL=C sort -k2 > expected.sha256`.
