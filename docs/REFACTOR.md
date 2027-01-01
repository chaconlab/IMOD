# Refactor record: IMOD

When the refactor started, IMOD was the upstream iMOD repository: the iMOD tools (`imode`,
`imc`, `imove`, `imodview`), iMORPH (`src/nmafit`), the Cartesian tools (`nmacm`, `nmatool`,
`pcatool`) and the helpers `pdb`, `rmsd` and `defprot`, each module with its own
Eclipse-generated makefile per configuration, and each repository of the family carrying its
own copy of the libraries (`libtools`, `libpdb`, `libvolume`, `libnma`, `libnmafit`,
`libgausscorr`) and of the command-line parser (`src/cmdl`, with a vendored `src/tclap`). It
is now the iMOD core of the family: `imode`, `imc`, `imove`, `imodview`, `imorph`, `ilmode`
and `rmsd` built by one CMake file, with every shared library and the parser coming from
chaconlib at configure time, and `nmacm`, `nmatool`, `pcatool`, `imodfit`, `pdb2vol` and
`voltool` gone to other repositories. Along the way iMORPH was split out and merged back,
iMODFIT and ilmode were merged in (2026-12-02 to 2026-12-09), and the result was split back
(2026-12-21) keeping iMORPH and ilmode; `inma` and `isearch` came in from the frozen `sbg`
tree at the same time. The rule over every step was that no change may alter a result. Each
one was checked against the golden outputs, and the fixes that do change an output are
listed in [Behaviour changes](#behaviour-changes).

## Baseline

| | |
|---|---|
| Original state | `0db2621` (2024-08-12, `version 1.0`, the last upstream commit before the refactor; first commit `793f5d6`, 2021-10-22; 131 upstream-era commits in the history now on `main`) |
| Build before | one Eclipse-generated makefile set per module and configuration: `src/<module>/Release_gcc` and `Release_intel` (98 such files over 16 modules at the baseline, `Release2_*` for `libpdb`, `Release_gcc_imorph` and `iMORPH_MKL_intel` for `src/nmafit`), driven by `compile_imod.sh`; ten GCC modules were compiled with `-U_FORTIFY_SOURCE` |
| Version now | `main` `c7cfd9b` |
| Built with | chaconlib `b50a8ba` (`IMOD_CHACONLIB_TAG` = `b50a8bac5407b0b7f906e366947ad6c8595aa363`) |

## What moved out

| What | Where | Commit |
|---|---|---|
| `src/libtools`, `src/libpdb`, `src/libvolume`, `src/libnma`, `src/libnmafit`, `src/libgausscorr`, `src/cmdl`, `src/tclap`, `includes/` | chaconlib, the one copy every chaconlab program builds from, fetched with CMake `FetchContent` and compiled here with the same flags | `9103983` (2026-12-21) |
| the command-line parser | chaconlib `chacon::cli`: upstream TCLAP 1.2.5 downloaded with a pinned hash, the vendored copies gone | `232c112` (2026-12-29) |
| `src/nmafit/nmafit.cpp`, `src/rmsd/rmsd.cpp`, `src/pdb/pdb.cpp` | chaconlib `apps/nmafit`, `apps/rmsd`, `apps/pdb`. IMOD compiles `nmafit.cpp` as iMORPH (no `-DFITTING`), IMODFIT compiles the same source with `-DFITTING` | `421ee2d` (2026-12-22) |
| `imodfit`, `pdb2vol`, `voltool`, `imodfit_test/`, `compile_imodfit.sh`, `README_imodfit.old` and their binaries (none of them in the baseline; they arrived with `e9e7abc` on 2026-12-03) | the [IMODFIT](https://github.com/chaconlab/IMODFIT) repository | `31153d8` (2026-12-21) |
| `nmacm`, `nmatool` (Cartesian NMA) | the NMA repository | `31153d8` (2026-12-21) |
| `pcatool` (`src/pcatool/pcatool.cpp`) | the NMA repository. It is principal component analysis of a multi-model PDB ensemble in Cartesian coordinates (its own banner: "Mon's PCA-tool"), so only NMA builds it and it did not go to chaconlib `apps/` | `39fabc7` (2026-12-28) |
| the `Release_gcc` and `Release_intel` directories and their makefiles (190 files) | deleted, replaced by the top-level `CMakeLists.txt` | `afff535` (2026-12-04); `c6226b3` the same day is the equivalent commit on the history line that brought ilmode |

`voltool` left twice: first with the fitting tools to IMODFIT in `31153d8`, then from
IMODFIT to chaconlib `apps/voltool` (chaconlib `d05f7e2`, 2026-12-28).

Two programs moved in rather than out. `inma` (`src/inma`) and `isearch`
(`src/confsearch/nmasearch.cpp`) came from the frozen `sbg` tree in `31153d8`. Only Intel
makefiles existed for them, so their GCC flags are new and were taken from the other iMOD
tools. They are behind `IMOD_BUILD_EXTRA_TOOLS` and are not part of the binaries the old
scripts built.

## Build system

One `CMakeLists.txt` at the top level, out-of-source, replacing every `Release_*`
directory. Two helpers do the work: `imod_add_library()` and `imod_add_tool()`, one call
each per old module directory, so the per-module flags of the makefiles stay visible and
attributable. `libpdb` is still built twice from the same 23 sources, as `pdb` (with
`-DVOLUME_INCLUDED`, for the volume and fitting tools) and as `pdb2` (without it, for the
iMOD tools and `rmsd`). `CMAKE_CXX_FLAGS_RELEASE` and friends are emptied on purpose:
CMake's own Release flags add `-DNDEBUG`, which the makefiles never had. No RPATH is
embedded, as in the old link lines.

Executables go to `bin/` (`IMOD_BIN_DIR`, tracked by git, so point verification builds
elsewhere), static libraries to `<build dir>/lib`. The GCC flavor keeps the historical
names with the `_gcc` suffix (`imode_gcc`, `imorph_gcc`, ...); the Intel flavor drops the
suffix except for `imorph_mkl`. Convenience targets `imod_all`, `ilmode_all` and
`imorph_all` build one family each. `CMAKE_EXPORT_COMPILE_COMMANDS` is on.

The options are `IMOD_INTEL`, `IMOD_USE_ENV_FLAGS`, `IMOD_BUILD_EXTRA_TOOLS`,
`IMOD_BIN_DIR` and `IMOD_CHACONLIB_TAG`; the README's Build options table gives each one.
Three of them exist to protect the numbers:

- `IMOD_USE_ENV_FLAGS` is `OFF`, and while it is `OFF` the `CXXFLAGS`, `CFLAGS`,
  `CPPFLAGS` and `LDFLAGS` of the environment are unset **before** `project()`. An active
  conda environment exports those variables, and `project()` reads `$ENV{CXXFLAGS}`
  during compiler detection, so unsetting them later would do nothing. Without this the
  build silently picks up `-march=native` and changes results.
- `IMOD_INTEL` selects `icpx` before `project()` (the compiler is frozen there) and,
  after `project()`, CMake stops if the compiler it actually picked is not `IntelLLVM`.
  That catches `-DIMOD_INTEL=ON` passed together with a `-DCMAKE_CXX_COMPILER` from
  another vendor, which would otherwise print the Intel toolchain and apply Intel-only
  flags while compiling with the wrong compiler.
- The Intel flavor adds `-fp-model=precise` (`5653a9e`, 2026-12-30). `icpx` defaults to
  `-fp-model=fast`, which reorders floating-point arithmetic.

One deliberate deviation from the makefiles: the ten GCC modules that passed
`-U_FORTIFY_SOURCE` no longer do. The flag was not cosmetic. The fortified `strcpy` aborted
every binary linking `libpdb` during static initialisation, before `main`, but the cause was
a real one-byte overflow that is now fixed in source (`2d89824`), so the GCC flavor builds
with the distribution's default `_FORTIFY_SOURCE`. The note in `CMakeLists.txt` records this
and the golden suite confirms the fortified build is byte-identical.

`compile.sh` and `compile_imod.sh` are thin wrappers: they pick the flavor, create
`build-gcc` / `build-intel`, forward any extra argument to the `cmake` configure step, and
exit non-zero if a build fails. `compile_imod.sh` builds only the `imod_all` target.
(`compile_imodfit.sh` went to IMODFIT with the fitting tools.)

## Code changes

Only what this repository's own history shows. The equivalent cleanups of the shared
libraries, including the merge of the float/double twin functions into templates, happened
in chaconlib and reach IMOD through the version it is built with.

**Repository shape.** `dd187b1` and `6ffa410` (2026-12-02) split iMORPH out; `4588d01`
and `e9e7abc` (2026-12-03) merged it and iMOD into iMODFIT; `6a73d6f` (2026-12-09) merged
ilmode in with its full history, so this repository built iMOD, iMODFIT, iMORPH and ilmode
from one set of libraries; `31153d8` (2026-12-21) split iMODFIT and NMA back out and left
IMOD as it is now. `abae4d5` (2026-12-09) moved the `morph/` and `REMD/` benchmark data of
ilmode to Git LFS across the whole history.

**Build.** `e782ff6` and `1b7da07` (2026-12-03) put `icpx -qmkl` in every Intel
configuration; `63850ff` (2026-12-03) added the GCC configurations and made
`compile_imod.sh` usable; `c6226b3` and `afff535` (2026-12-04) replaced the Eclipse files
with CMake; `3ff9d61` and `08029fb` (2026-12-04) removed the Eclipse-generated `.gitignore`
placeholders; `e9ddf98` (2026-12-23) fixed the Intel link of ilmode (`-ipo` is needed when
linking too, its objects are LLVM bitcode); `5653a9e` (2026-12-30) added `-fp-model=precise`.

**Commented-out code and unused variables.** `a3ed155` (2026-12-29) removed commented-out
code (every file token-identical once comments are stripped); `dddd49b` (2026-12-29)
removed the declarations and dead assignments gcc reports as unused.

**Wording.** `0c5cbdc` (2026-12-28) renamed the remaining rude words in identifiers,
comments, debug file names and one help string. The renamed identifiers are new names that
did not exist anywhere in the tree; the code is otherwise unchanged.

**Long functions split.** All in `imode.cpp`, all with the body moved verbatim:
`0350b03` (2026-12-15) collapsed the four identical interactive breakpoints into one
`debug_pause()`; `7798f6f` (2026-12-29) merged 23 duplicate saved-file append blocks into
`append_saved_file()`; `e3d6c9b` (2026-12-29) extracted the contact-method switch into
`build_contacts()`; `d10086e` (2026-12-29) moved four `main()` blocks into
`coarse_grain_model()`, `center_on_com()`, `write_command_log()` and `set_nevec()`;
`f4179a9` (2026-12-30) moved the remaining cohesive blocks (predicted-IC count,
single-residue segment check, first-eigenvalue printout, Hessian and kinetic matrix
construction, diagonalization, deformability, Cartesian and distance covariance, V/W array
freeing) into static helpers.

**Command-line parser.** `232c112` (2026-12-29) switched the seven sources that carry a
`main()` here (`imode`, `imc`, `imove`, `imodview`, `ilmode`, `isearch`, `defprot`) to
`chacon::cli`. The option names, the help text and the parse behaviour are upstream TCLAP's;
only the include and the namespace change. `inma` takes no options, and `imorph` and `rmsd`
went with `apps/` to chaconlib before this commit.

**Shipped binaries.** The tracked `bin/` was rebuilt after each step that could move a
byte: `015b866`, `2bddba6`, `9a7ae75` (2026-12-04), `4fffbfc` and `7ca14b8` (2026-12-23),
`8702f2b`, `8dd315a`, `c8c3c34`, `8601d6c`, `d95cc80`, `479d1bd`, `699d081` and `c7cfd9b`
(2026-12-30).

## Behaviour changes

Every change that can alter an output. All of them are fixes of a crash, a hang, an
out-of-range read or uninitialised memory, accepted by the owner, except `01337b2`, which
only makes an existing code path reachable through a new option.

| Commit | Change | Where the reference comes from |
|---|---|---|
| `ccf9246` (2026-12-03) | `nmafit.cpp`: `delta_avgscore` was written to the score file before its first assignment, so the `D_Score_Avg` column held garbage. It now starts at 0. | The golden manifest was created after this fix (from IMODFIT `4588d01`), so no hash was regenerated. |
| `ccf9246` | `nmafit.cpp`: in the CA model, 6D pose refinement called `minWRmsd()` on the N,CA,C selections with the weight profile of the coarse-grained model, about three times shorter, reading past the array. It now uses its own profile `prof_wrmsd2`. CA-model iMORPH trajectories change: final RMSD 6.96 A instead of 7.05 A. | `tests/golden/expected.sha256` `imorphCA/*`; `tests/golden/README.md` explains the difference against the standalone IMORPH repository. |
| `ccf9246` | the rest of the same commit: double `delete` in `MacroInfo::get_ss()`, `free()` on `new`'ed objects in `Condition.cpp` and `MacroV.cpp`, `Align_backbone()` returning pointers to stack arrays, five 5-character hydrogen names overflowing `atom_name[5]` in `ResIni.cpp`, a pthread worker falling off the end of a non-void function in `libnma_hessian.cpp`, `fmod.cpp` reading an uninitialised `sum`, missing virtual destructors in `cmdl`, and the printf format mismatches | No golden change: the seeded `imodfit` and heavy-atom `imorph` runs stayed byte-identical. |
| `e2c3468` (2026-12-04) | `t_aa_atom_p::atom_name` widened to `char[6]`: five 5-character literals were copied into `char[5]`, so the NUL wrote one byte past the member and those names could never match a PDB name. | None needed: `sizeof(t_aa_atom_p)` and the member offsets are unchanged (the sixth byte was padding), no output moved. |
| `2d89824` (2026-12-04) | `Element::sym` widened to `char[3]`: `strcpy` of a two-character symbol wrote the NUL one byte past `char[2]`, in the static element table built before `main()`. | None needed: `sizeof(Element)` and the offsets are unchanged. It is what allowed `-U_FORTIFY_SOURCE` to be dropped. |
| `eea375a` (2026-12-30) | `imode`: a PDB path longer than 299 characters aborted in `strcpy`, and one of about 100 characters corrupted the heap through the 20-byte `Tname` id that `Macromolecule(file_pdb)` fills with an unchecked `memcpy`. Path buffers are now `PATH_BUF` (4096) and the molecule is created with `Macromolecule()` and read with `readPDB()`. | Previously crashed, so no reference existed. The golden paths are short and unchanged. |
| `2f39e94` (2026-12-30) | `imode -P 2` (Hinsen's function) never built the pair list: `nipa` was uninitialised and `decint` was the 1-element `malloc`, so the run aborted with heap corruption on every input. It now builds the list with `make_ipas_new0()` at the `--k1_c` cutoff (default 10 A). The cutoff is a choice, Hinsen's function has none. | No golden case reaches it: the `imod` suite passes `-P 2` together with `--func`, and `--func` overrides the contact method to 3. |
| `f1e34c9` (2026-12-30) | `imove -m 0` and `imode -m 0 --nomodel` crashed on a PDB without N, CA and C in every residue. The check moved to `src/ncac_check.h`, per protein residue, so inputs with ligands, ions or alternate locations are still accepted. `imc` uses it too, replacing a check that rejected those inputs. | Error path, no golden change. |
| `ff571f0` (2026-12-30) | `imode --kinetic 1` and `11` have no builder, so `mass_tr` stayed `NULL` and `dsdrv1_AP_BP_W_mon()` dereferenced it. Any method without a builder now exits with a message. | Crash path, no golden change. |
| `d8ab125` (2026-12-30) | `imode --hessian 1\|11\|12 --kinetic 3` (and `30`): the derivatives array was computed only for methods 0 and 10, so `kinetic_naive()` segfaulted. Methods 3 and 30 were added to the condition; their eigenvalues now agree with `--kinetic 0`. | New working path, previously a segfault, so no reference existed. The golden suite runs `--hessian 0 --kinetic 0` and does not reach it. |
| `b86e69b`, `38a2385`, `5d0c435` (2026-12-30) | `imode` with the V/W arrays and an output model other than the input model: the arrays were built from `molNCAC`/`coordNCAC`, which are only set for model 0, so `vwMCA3x()` and `di2cartVW()` segfaulted or read past the allocation. They are now built from the output model, and the conversion is given the output model type `modelf`. | Golden `imodVW` case (`6f364c4`, `547b63e`). |
| `231f853` (2026-12-30) | `imove -m 3`: `molNCACx` was assigned only for model 0 although the centering and movie code read it for models 0 and 3, so `pdbIter` ran on an uninitialised pointer and `imove -m 3 --mov 0\|1\|2` segfaulted. It now points at the model. | Golden `imodVW` case. |
| `b31b7d5` (2026-12-30) | `imc --mov 1` tested `body1[l][atom]` as a per-atom boolean, but `body1[l]` holds the boundary information of internal coordinate `l`, so it read past the allocation and moved the wrong atoms. It now uses the semantics of `di2cartVW()`. With the same frames and seed, the CA-distance matrices of `--mov 1` equal those of `--mov 0` for `-m 0`, `2` and `3` (they differed by up to 120 for `-m 0` and 46 for `-m 3`). | Golden `imodVW` case, which asserts each `_vw` output hashes like its `_k` twin. |
| `01337b2` (2026-12-30) | `imc`: added `--nomodel`, for a PDB that already is the coarse-grained model. The code supported it, no option enabled it. | New option; the golden suite does not use it. |
| `3e68eb9` (2026-12-30) | built with chaconlib `79eb2c7`, which fixes the errors found in the review of the tools and file formats. The console output now says `Target PDB`. | `tests/golden/expected.sha256`: the hash of `imorphCA/run.out` was regenerated. |
| chaconlib `6b16e4a`, `c959fc8`, `88f39dd`, `c7ebb32`, `a152fa3`, `3d6bd68`, `b50a8ba` (2026-12-30) | fixes that reach IMOD through the libraries: the Intel `imode --save_cart` wrote wrong Cartesian modes because `libnma` used an uninitialised mass; residues too short for the C5 model now end with an error instead of a crash or NaN modes; long file paths and two crashes of the CA model; `vwMCA3x` body boundary. | Each chaconlib update was rerun against the golden suite; the shipped binaries were rebuilt (`d95cc80`, `479d1bd`, `8601d6c`, `c7cfd9b`). |

The golden suite itself grew: `6f364c4` (2026-12-30) added the `imodVW` case for the
V/W-array path next to the K-matrix path, and `547b63e` extended it to `-m 2`. Both were
written against the build with the fixes above and fail without them.

## Bugs left in place

This repository has no `ISSUES.md`; the items deliberately left unfixed are recorded in
`tests/golden/README.md` and `VERIFICATION.md`. They are bugs, not design choices.

The one the golden suite deliberately excludes: `imove --mov 2` at `-m 3` differs from
`--mov 0` by up to 1.18 A, because `--mov 2` uses the rotation method instead of the
Jacobian method. It was reported by the author of the fixes and not investigated, so it is
not in the suite. Two more are worth knowing before reading an output: the Hinsen distance
cutoff that `imode -P 2` now uses (`2f39e94`) is a choice, the original code never
specified one, and the CA-model iMORPH case `imorphCA` cannot be compared to the original
program at all because the original depends on uninitialised heap (see below).

## How the refactor was verified

See [VERIFICATION.md](../VERIFICATION.md), which is the record; this is the summary. The
original is the program built from `main` at `0db2621`, compiled in a scratchpad clone with
`compile_imod.sh` (the shipped binaries were used where the source does not build alone,
and `pcatool` and `nmatool` were compiled by hand because upstream had Intel makefiles only
for them). Same inputs and seeds as the runs on `HEAD`. Checked on 2026-12-29, and also on
2026-12-28.

What was compared, and what came out: `imode` on ADK, HIV-1 protease, GroEL monomer and
Onconase (model 1) with the Cartesian, dcovar, covar-text and K-file outputs and
deformability: eigenvalues identical, eigenvectors at |cos| 1 with a maximum difference of
1e-12, and the model, def, mob, Kfile, dcovar and defmob files byte-identical. iMORPH on
ADK with four seeds at `-m 2`: model, fitted, target, movie and rmsd byte-identical,
`score.txt` differing only in the TIME line; `imorph_reference.dih` columns 9 to 12 hold
uninitialised values (about 3e15) in the original in three of the four runs, where
`HEAD` prints 0.000. The IMOD golden case (`imode`, `imove`, `imc`, `imodview`) is identical.
Against the public iMODS server, on its own example jobs: eigenvalues within 1.2e-8
relative, |cos| 1.000000, PDB identical; the ADK morph gives 1.692 to 1.745 A post-fit over
12 seeds against the server's 1.7372 A, and the server runs iMORPH v1.41 against this
tree's v1.9.

What was not covered, or did not match: the case `imorphCA` (`imorph -m 0`, 1oel to 1aon,
seed 7, 3000 iterations) does not match the original, because the original depends on
uninitialised heap. Its final RMSD after 600 iterations is 12.83, 13.48 and 14.30 under
`MALLOC_PERTURB_` 85, 165 and off, while `HEAD` gives 14.0866 every time; at 3000 iterations
`HEAD` gives 6.9587 against the original's 7.0516. The `expected.sha256` entry for
`imorphCA` matches `HEAD`, not the original. `ilmode`, `inma` and `isearch` have no
counterpart in `0db2621` and were not compared. The golden hashes hold for the `*_gcc`
binaries only (GCC 13, reference BLAS/LAPACK, ARPACK, FFTW3, x86-64); the Intel flavor and
any other math library need their own manifest.

## Records elsewhere

- [chaconlib/REPO_DESIGN.md](https://github.com/chaconlab/chaconlib/blob/main/REPO_DESIGN.md):
  the repository layout, the placement rules and the version each consumer is built with.
- [chaconlib/DIVERGENCES.md](https://github.com/chaconlab/chaconlib/blob/main/DIVERGENCES.md):
  the verdict for every shared file whose copies had diverged between the repositories.
- [VERIFICATION.md](../VERIFICATION.md): this repository's check against the original.
- [tests/golden/README.md](../tests/golden/README.md): what each golden suite runs, how many
  outputs it checks, where the hashes came from and what they do not cover.
- `ISSUES.md`: this repository does not have one. The items left unfixed are in
  [Bugs left in place](#bugs-left-in-place) and in the two files above.

## Fresh clone check (2026-12-30)

Checked on a machine that had never held this code: a login node of the Ladon cluster,
AlmaLinux 9.9, CMake 3.31.8, g++ 11.5.0. Cloned from the public remote at `c7cfd9b`, then the
quick start as this README writes it, and then the quick-start example with the binary that build
produced. Configure was given `-DCMAKE_PREFIX_PATH=<prefix>` because the node ships no development
packages for FFTW3, LAPACK/BLAS, ARPACK or NLopt; that prefix came from conda-forge, and running
the programs needed its `lib` on `LD_LIBRARY_PATH`. Result: the default build exits 0 and produces 50 executables. Both quick-start examples run: the ilmode loop case in `ilmode_test/` and `imode_gcc imod_test/1ab3.pdb`. ARPACK, LAPACK, BLAS and the gfortran runtime were taken from the prefix.
