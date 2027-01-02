# iMOD, iMORPH and ilmode

iMOD is a versatile toolkit to perform Normal Mode Analysis (NMA) in internal coordinates (IC) on both protein and nucleic acid atomic structures. Vibrational analysis, motion animations and Monte-Carlo simulations can be easily carried out at different scales of resolution using this toolkit. You can also have access to the latest version from our <a href="http://imods.chaconlab.org/">iMODS</a> online server. This repository also includes iMORPH, for morphing between two conformations, and ilmode, for loop motion; iMODFIT, for flexible fitting into EM maps, is built from this repository's `src/nmafit/nmafit.cpp` by the [iMODFIT](https://github.com/chaconlab/IMODFIT) repository.

<table>
     <tr>
        <td><strong>iMODFIT</strong> is an efficient tool for flexible fitting of atomic structures into EM maps based on Normal Mode Analysis in Internal Coordinates. Flexible fitting in internal coordinates with a reduced number of normal modes provides a natural way to alleviate overfitting distortions, such as poor resolution, map defects (e.g., scale inaccuracies, missing densities, resolution anisotropy), or even partial correspondence between the map and the atomic structure.</td>
        <td><a href="https://chaconlab.org/images/sbg/publications/JSB2013cover_YingYang.jpg" target="_blank" rel="noopener noreferrer"><img style="border: 1px solid #000000; margin: 1px; float: right;" title="Click to see a high resolution version of the central image (generated with iMODFIT)" src="https://chaconlab.org/images/publications/JSB2013cover.gif" alt="" width="110" height="150" /></a></td>
     </tr>
</table>

#### References

- López-Blanco JR, Garzón JI, Chacón P. (2011). iMod: multipurpose normal mode analysis in internal coordinates. Bioinformatics. 27 (20): 2843-2850.<a href="http://www.ncbi.nlm.nih.gov/pubmed/21873636"><img src="https://chaconlab.org/images/publications/pubmed.jpg" alt="" align="top" border="0" /></a><a href="https://chaconlab.org/PDF/Bioinformatics2011.pdf"><img src="https://chaconlab.org/images/publications/acrobaticon4.gif" alt="" border="0" /></a>

- López-Blanco JR, Chacón P. (2013). iMODFIT: efficient and robust flexible fitting based on vibrational analysis in internal coordinates (2013).  JSB 184(2):261–270<a href="http://www.sciencedirect.com/science/article/pii/S1047847713002165"><img src="https://chaconlab.org/images/publications/pubmed.jpg" alt="" align="top" border="0" /></a><a href="https://chaconlab.org/PDF/jsb2013.pdf"><img src="https://chaconlab.org/images/publications/acrobaticon4.gif" alt="" border="0" /></a>

iMODFIT has been used by different groups to obtain impressive flexible fittings of:

<sub><sup><sup><sup>
<p>Yeast Golgi AP-3 complex (<a href="https://www.sciencedirect.com/science/article/pii/S0021925821011406" target="_blank" rel="noopener noreferrer">Schoppe et al., J. Biol. Chem. 2021</a>) <br /> Papillomavirus E1 helicase replication fork (<a href="https://www.nature.com/articles/s41467-021-25843-6" target="_blank" rel="noopener noreferrer">Javed et al., Nat. Commun. 2021</a>) <br /> Human Integrin αIIbβ3 receptor (<a href="https://www.pnas.org/content/118/37/e2105004118" target="_blank" rel="noopener noreferrer">Sorrentino et al., PNAS 2021</a>) <br /> Human GluN2A and GluN2B NMDA receptors (<a href="https://www.nature.com/articles/s41467-021-25058-9" target="_blank" rel="noopener noreferrer">Tian et al., Nat. Commun. 2021</a>) <br /> Human Alpha2-macroglobulin (<a href="https://www.sciencedirect.com/science/article/abs/pii/S0141813021012642" target="_blank" rel="noopener noreferrer">Jourdi et al., Int. J. Biol. Macromol. 2021</a>) <br /> Vibrio cholerae DnaB helicase (molecular replacement) (<a href="https://academic.oup.com/nar/article/49/11/6569/6295545" target="_blank" rel="noopener noreferrer">Marsin et al., Nucleic Acids Res. 2021</a>) <br /> Vegetable Hsp21-DXPS complex (<a href="https://www.nature.com/articles/s41467-021-23338-y" target="_blank" rel="noopener noreferrer">Yu et al., Nat. Commun. 2021</a>) <br /> Human PRC2-activating cofactors JARID2 and AEBP2 (<a href="https://science.sciencemag.org/content/371/6527/eabc3393.full" target="_blank" rel="noopener noreferrer">Kasinath et al., Science 2021</a>, see Supplementary) <br /> Porcine Cardiac Actomyosin Complex (<a href="https://doi.org/10.1016/j.str.2020.09.013" target="_blank" rel="noopener noreferrer">Risi et al., Structure 2021</a>)<br /> <br /> Human tyrosine hydroxylase (<a href="https://europepmc.org/article/ppr/ppr214977" target="_blank" rel="noopener noreferrer">Valpuesta et al., Europe PMC 2020</a>)<br /> SARS-CoV-2 Spike prefusion structures (<a href="https://journals.iucr.org/m/issues/2020/06/00/fq5016/index.html" target="_blank" rel="noopener noreferrer">Melero et al., IUCrJ 2020</a>) <br /> Coxsackievirus B-3 virus-like particles (<a href="https://www.mdpi.com/2076-2607/8/9/1287/htm" target="_blank" rel="noopener noreferrer">Hankaniemi et al., Microorganisms 2020</a>) <br /> Chicken Focal Adhesion Kinase (<a href="https://doi.org/10.15252/embj.2020104743" target="_blank" rel="noopener noreferrer">Acebrón et al., EMBO J. 2020</a>) <br /> Asymmetric anthrax lethal toxin (<a href="asymmetric anthrax lethal toxin" target="_blank" rel="noopener noreferrer">Antoni et al., PLoS Pathog. 2020</a>) <br /> Shigella type III needle complex (<a href="https://doi.org/10.1371/journal.ppat.1008263" target="_blank" rel="noopener noreferrer">Lunelli et al., PLoS Pathog. 2020</a>) <br /> Human ID2 complex on DNA (<a href="https://doi.org/10.15252/embr.202050133" target="_blank" rel="noopener noreferrer">Rennie et al., EMBO Rep. 2020</a>)<br />Prokaryotic LdcI–RavA cage-like complex (<a href="https://www.nature.com/articles/s42003-020-0772-0" target="_blank" rel="noopener noreferrer">Jessop et al., Communications Biology 2020</a>)<br /> Murine Perforin-2 (<a href="https://advances.sciencemag.org/content/6/5/eaax8286.full" target="_blank" rel="noopener noreferrer">Ni et al., Science Advances 2020</a>)<br />Human BBSome (<a href="https://elifesciences.org/articles/53910" target="_blank" rel="noopener noreferrer">Klink et al., Elife 2020</a>)<br /> <br /> Capsids from bacteriophage SPP1 (<a href="https://www.nature.com/articles/s41467-019-12790-6" target="_blank" rel="noopener noreferrer">Ignatiou et al., Nat. Commun. 2019</a>)<br /> Lysine decarboxylase (LdcA) from P.aeruginosa   (<a href="https://www.sciencedirect.com/science/article/pii/S0969212619303442" target="_blank" rel="noopener noreferrer">Kandiah et al., Structure 2019</a>)<br />TcA toxins components (<a href="https://advances.sciencemag.org/content/5/10/eaax6497.full" target="_blank" rel="noopener noreferrer">Leidreiter et al., Science Advances 2019</a>)<br />Yeast Remodeling the Structure of Chromatin complex (<a href="https://elifesciences.org/articles/54449" target="_blank" rel="noopener noreferrer">Patel et al., eLife 2019</a>, see Supplementary)<br />Human dynein-2 complex (<a href="https://www.nature.com/articles/s41594-019-0286-y" target="_blank" rel="noopener noreferrer">Toropova et al., Nat. Struct. Mol. Biol. 2019</a>)<br />Human mLST8–CCT complex (<a href="https://www.nature.com/articles/s41467-019-10781-1" target="_blank" rel="noopener noreferrer">Cuéllar et al., Nat. Commun. 2019</a>)<br />Tc holotoxin (<a href="https://www.pnas.org/content/116/46/23083" target="_blank" rel="noopener noreferrer"><span class="highwire-citation-authors"><span class="highwire-citation-author first hw-author-orcid-logo-wrapper" data-delta="0"><span class="nlm-surname">Roderer </span></span></span>et al., PNAS 2019</a>)<br /> Prokaryotic aminopeptidase TET2 (<a href="https://www.nature.com/articles/s41467-019-10490-9" target="_blank" rel="noopener noreferrer">Gauto et al., Nat. Commun. 2019</a>)<br />Prokaryotic potassium channel MloK1 (<a href="https://www.nature.com/articles/s41467-019-09661-5" target="_blank" rel="noopener noreferrer">Righetto et al., Nat. Commun. 2019</a>)<br /> <br /> Murine NMDA receptor (<a href="http://emboj.embopress.org/content/early/2018/11/05/embj.201899894" target="_blank" rel="noopener noreferrer"><span class="highwire-citation-authors"><span class="highwire-citation-author first" data-delta="0"><span class="nlm-surname">Esmenjaud</span></span></span> et al., <span class="highwire-cite-metadata-journal highwire-cite-metadata loaded">EMBO </span>2018</a>)<br /> Human Membrane Attack Complex (<a href="https://www.nature.com/articles/s41467-018-07653-5" target="_blank" rel="noopener noreferrer">Menny et al., Nat. Commun. 2018</a>)<br /> α-Xenorhabdolysin pore-forming toxin (<a href="https://elifesciences.org/articles/38017" target="_blank" rel="noopener noreferrer">Schubert et al., eLife 2018</a>)<br /> Human nicotinic acetylcholine receptor α7 (<a href="http://molpharm.aspetjournals.org/content/93/2/128" target="_blank" rel="noopener noreferrer">Newcombe et al., Mol. Pharmacol. 2018</a>)<br />Human PRC2-dinucleosome (<a href="https://www.nature.com/articles/s41594-018-0023-y" target="_blank" rel="noopener noreferrer">Poepsel et al., Nat. Struct. Mol. Biol. 2018</a>) <br /> Human PRC2 (<a href="http://science.sciencemag.org/content/early/2018/01/17/science.aar5700.full" target="_blank" rel="noopener noreferrer">Kasinath et al., Science 2018</a>) <br /> Human Robo1 ectodomain (<a href="https://www.sciencedirect.com/science/article/pii/S0969212617304021" target="_blank" rel="noopener noreferrer">Aleksandrova et al., Structure 2018</a>) <br /> <br /> AAA+ chaperone ClpC from E.coli (<a href="https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5699869/" target="_blank" rel="noopener noreferrer">Carroni et al., eLife 2017</a>) <br /> NAIP5/NLRC4 murine inflammasome (<a href="http://science.sciencemag.org/content/358/6365/888" target="_blank" rel="noopener noreferrer">Tenthorey et al., Science 2017</a>) <br /> Actin 1 filament from malaria parasite (<a href="http://www.pnas.org/content/114/40/10636.abstract" target="_blank" rel="noopener noreferrer">Pospich et al., PNAS 2017</a>) <br /> Mitotic kinesin MKLP2 (<a href="https://elifesciences.org/articles/27793" target="_blank" rel="noopener noreferrer">Atherton et al., eLife 2017</a>) <br />Hsp100 disaggregase from E.coli (ClpB) (<a href="http://advances.sciencemag.org/content/3/8/e1701726" target="_blank" rel="noopener noreferrer">Deville et al., Science Advances 2017</a>) <br /> Yeast R2TP complex (<a href="http://www.cell.com/structure/abstract/S0969-2126%2817%2930150-8" target="_blank" rel="noopener noreferrer">Rivera-Calzada et al., Structure 2017</a>) <br /> <br /> Human parechovirus 3 (<a href="http://www.nature.com/articles/ncomms11387" target="_blank" rel="noopener noreferrer">Shakeel et al., Nat. Commun. 2016</a>) <br /> TcdA1 toxin (<a href="http://www.nature.com/nsmb/journal/vaop/ncurrent/full/nsmb.3281.html" target="_blank" rel="noopener noreferrer">Gatsogiannis et al., Nat. Struct. Mol. Biol 2016</a>)<br /> Yeast RNA polymerase I (<a href="http://www.nature.com/ncomms/2016/160715/ncomms12126/full/ncomms12126.html" target="_blank" rel="noopener noreferrer">Pilsl et al., Nat. Commun. 2016</a>)<br />PRC1-microtubule complex (<a href="http://www.pnas.org/content/113/34/9430.full" target="_blank" rel="noopener noreferrer">Kellogg et al., PNAS 2016</a>)<br />Human p53/RNA polymerase II complex (<a href="http://genesdev.cshlp.org/content/30/22/2527.full" target="_blank" rel="noopener noreferrer">Singh et al., Genes &amp; Dev. 2016</a>)<br />Human cytoplasmic actomyosin complex (<a href="http://www.nature.com/nature/journal/vaop/ncurrent/full/nature18295.html" target="_blank" rel="noopener noreferrer">Von der Ecken et al., Nature 2016</a>)<br /> Human TFIID (<a href="http://www.nature.com/nature/journal/v531/n7596/full/nature17394.html" target="_blank" rel="noopener noreferrer">Lauder et al., Nature 2016</a>) <br /> RavA ATPase (<a href="http://www.ncbi.nlm.nih.gov/pmc/articles/PMC4832331/" target="_blank" rel="noopener noreferrer">Kandiah et al., Sci Rep. 2016</a>) <br /> <br /> DnaK<sub>NBD</sub>-GrpE complex (<a href="http://www.jbc.org/content/290/16/10083.full" target="_blank" rel="noopener noreferrer"> Melero et al., JBC. 2015</a>) <br /> Human parechovirus 1 (<a href="http://jvi.asm.org/content/89/18/9571.full" target="_blank" rel="noopener noreferrer">Shakeel et al., J. Virol. 2015</a>) <br /> <br /> Mature HIV-1 capsid (<a href="http://www.ncbi.nlm.nih.gov/pmc/articles/PMC3729984/" target="_blank" rel="noopener noreferrer">Zhao et al., Nature. 2013</a>, see Supplementary)<br />Human coxsackievirus (enterovirus) (<span id="bb0230"><a id="ancbb0230" class="intra_ref" href="http://jvi.asm.org/content/87/7/3943.full" target="_blank" rel="noopener noreferrer">Shakeel et al., J. Virol. 2013</a></span>) <br /> <br /> ATP synthase from T.thermophilus (<span id="bb0130"><a id="ancbb0130" class="intra_ref" href="http://www.nature.com/nature/journal/v481/n7380/full/nature10699.html" target="_blank" rel="noopener noreferrer">Lau and Rubinstein, Nature 2012</a></span>) <br /> Yeast vacuolar ATPase (<span id="bb0185"><a id="ancbb0185" class="intra_ref" href="https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3496068/" target="_blank" rel="noopener noreferrer">Oot et al., Structure 2012</a></span>)</p>
</sup></sub></sub></sub>

This repository contains three tools that share the same normal mode analysis libraries (`libnma`, `libpdb`, `libtools`, from [chaconlab/chaconlib](https://github.com/chaconlab/chaconlib), fetched at configure time):

- **iMOD** (iMODE, iMOVE, iMODVIEW, iMC) computes, animates and visualizes normal modes and runs Monte-Carlo simulations. See the <a href="#iMOD_guide">iMOD user guide</a>.
- **iMORPH** computes a morphing trajectory between two conformations (source: `apps/nmafit/nmafit.cpp` in chaconlib; the iMODFIT repository builds the same source with `-DFITTING`). See <a href="#iMORPH">iMORPH</a>.
- **ilmode** moves closed loops (or any segment between two fixed anchors) with local normal modes in internal coordinates, for loop conformational sampling and loop morphing (`src/ilmode/ilmode.cpp`). See <a href="#ilmode">ilmode</a>.

Step-by-step examples for iMOD and iMORPH are in [TUTORIAL.md](TUTORIAL.md) (its iMODFIT part applies to the iMODFIT repository); the ilmode examples are in its section below.

Related repositories: [iMODFIT](https://github.com/chaconlab/IMODFIT) (`imodfit`, `pdb2vol`, `voltool`) and NMA (Cartesian normal mode tools such as `nmacm`, `nmatool` and `pcatool`, formerly built here). Optional extras built with `-DIMOD_BUILD_EXTRA_TOOLS=ON`: `pdbtool`, `defprot`, `inma` (NMA in internal coordinates) and `isearch` (internal-coordinate conformational search, `src/confsearch`).

The ilmode benchmark sets in `ilmode_benchmarks/` (about 1.27 GB) are stored with Git LFS; see <a href="#ilmode_data">ilmode data</a>.

## Quick start

```bash
git clone https://github.com/chaconlab/IMOD.git
cd IMOD
cmake -S . -B build
cmake --build build -j
```

The executables land in `bin/`, which is tracked and already holds precompiled Linux binaries (`*_gcc`: GCC with reference BLAS/LAPACK; `*_mkl` or no suffix: Intel oneAPI icpx with MKL), and the static libraries in `build/lib`. This repository builds `imode`, `imc`, `imove`, `imodview`, `imorph`, `ilmode`, `rmsd` and `xtctool`, under their historical names with the `_gcc` suffix in the default GCC flavor. Because `bin/` is tracked, a rebuild done to verify something else should use `-DIMOD_BIN_DIR=<dir>` so the shipped binaries stay as they are.

Smoke test, on the input that is in the clone. It is the command of the `ilmode_loop_motion` test that CMake registers, with another output prefix:

```bash
cd ilmode_test && ../bin/ilmode_gcc 3hsz.pdb 81 93 --chain A -i 1 -o _smoke -m 2 -s 0 -a 1 --rmsd 1.0 --drmsd 0.5 --seed 7
```

It ends with a `Processed in ...` line and leaves its `3hsz_smoke_*` outputs in `ilmode_test/`. For the iMOD tools themselves, `cd imod_test && ../bin/imode_gcc 1ab3.pdb -o smoke` writes `smoke_model.pdb`, `smoke_ic.evec` and `smoke.log`.

chaconlib, the shared libraries and the command-line parser every tool here links, is fetched at configure time by CMake `FetchContent` at the commit in `IMOD_CHACONLIB_TAG`, so the first configure needs network access. An existing checkout can be used with `-DFETCHCONTENT_SOURCE_DIR_CHACONLIB=<path>`.

The clone holds the `ilmode_benchmarks/` sets in Git LFS (about 1.27 GB). `GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/chaconlab/IMOD.git` takes the code, the binaries and the test inputs only; nothing below needs the benchmarks.

## Requirements

| Dependency | Needed for | Notes |
|---|---|---|
| CMake 3.16 or later | the build | `cmake_minimum_required(VERSION 3.16)` |
| g++ (default) or Intel oneAPI `icpx` | every target | `icpx` only with `IMOD_INTEL=ON`; CMake checks the compiler id after `project()` and stops on a mismatch |
| ARPACK (`libarpack`) | `imode`, `imove`, `imodview`, `imc`, `imorph`, and the extras `inma`, `isearch`, `defprot` | found with `find_library(IMOD_ARPACK_LIB NAMES arpack)`; configure stops if it is absent. `ilmode` does not use it |
| LAPACK and BLAS | every tool except `rmsd` and `pdbtool` | GCC flavor: `-llapack -lblas`, falling back to `find_package(LAPACK)` when those two are not found (OpenBLAS is accepted). With `IMOD_INTEL=ON` they come from MKL through `-qmkl` |
| gfortran runtime | the ARPACK tools and `imorph` | linked by name after ARPACK and LAPACK, as the old makefiles did |
| FFTW3 single precision (`libfftw3f`, `fftw3.h`) | `imorph` | required in the GCC flavor; with `IMOD_INTEL=ON` MKL's FFTW3 wrapper headers are looked up instead and the search is not fatal |
| chaconlib | every target | fetched at configure time, built here, no install step |
| Git LFS | only `ilmode_benchmarks/` | not needed to build, to run the smoke test or to run the golden suite |
| `rt`, `pthread`, `quadmath` | the tools that link them | part of the C toolchain, nothing to install separately |

If a dependency is missing, configure stops with a message naming it. Point CMake at non-standard locations, or at a conda prefix, with `-DCMAKE_PREFIX_PATH=<prefix>`.

## Build options

| Option | Default | Effect |
|---|---|---|
| `IMOD_INTEL` | `OFF` | Intel oneAPI `icpx` with MKL (`-qmkl`) instead of g++ with reference LAPACK/BLAS. The binaries lose the `_gcc` suffix, except `imorph_mkl`. Adds `-fp-model=precise`, because the `icpx` default (`fast`) reorders floating-point arithmetic. `icpx` is looked up before `project()`, which freezes the compiler, and after `project()` CMake stops if the compiler it actually picked is not `IntelLLVM`; that catches this option passed together with a `-DCMAKE_CXX_COMPILER` from another vendor |
| `IMOD_USE_ENV_FLAGS` | `OFF` | While `OFF`, the `CXXFLAGS`, `CFLAGS`, `CPPFLAGS` and `LDFLAGS` of the environment are cleared before `project()`, so an active conda environment cannot add `-march=...` and silently change the numbers. `ON` keeps them |
| `IMOD_BUILD_EXTRA_TOOLS` | `OFF` | Also builds `inma`, `isearch`, `pdbtool` (`pdb` in the Intel flavor) and `defprot` (Intel only), with the `libenergy` they need. These are the tools that had an old `Release_*` directory but that the `compile*.sh` scripts never ran; the default build produces exactly the binaries the old scripts did |
| `IMOD_BIN_DIR` | `<repo>/bin` | Where the executables are written. `bin/` is tracked and holds the shipped binaries, so a verification build should point this elsewhere |
| `IMOD_CHACONLIB_TAG` | `6685764e64546d8c70a6a9acea8588ef53b2ed0f` | The chaconlib commit `FetchContent` checks out |
| `FETCHCONTENT_SOURCE_DIR_CHACONLIB` | unset | Path of a local chaconlib checkout, used instead of the download |

## Other flavors

Intel oneAPI (load the oneAPI environment first, so that `icpx` is in `PATH`):

```bash
cmake -S . -B build-intel -DIMOD_INTEL=ON
cmake --build build-intel -j
```

Optional extra tools:

```bash
cmake -S . -B build-extra -DIMOD_BUILD_EXTRA_TOOLS=ON
cmake --build build-extra -j
```

Partial builds, through the targets:

```bash
cmake --build build --target imod_all     # imode, imc, imove, imodview
cmake --build build --target imorph_all   # imorph and rmsd
cmake --build build --target ilmode_all   # ilmode
```

**Intel flavor.** The `IMOD_INTEL=ON` flags come from the icc-era Eclipse makefiles. Tested on 2026-12-23 with icpx 2026.2.1 and MKL 2026.2.2 from conda, which has no `fftw3.h`: `export PATH=<intel env>/bin:$PATH MKLROOT=<intel env>`, and `-DCMAKE_PREFIX_PATH=<prefix with ARPACK and fftw3.h>`. The build passes `-fp-model=precise`: the icpx default (`fast`) reorders floating-point arithmetic. Every default tool builds and runs the golden suites. Against g++, normal modes agree to 1e-12, the PDB files of `imove`, `imc` and `rmsd` are identical and most `ilmode` cases agree to 0.001 A; the `ilmode` morph differs by up to 0.2 A along the path and 0.007 A at the end. `imode --save_cart` agrees to 1e-12 since 2026-12-30; the Intel binaries shipped before that date wrote wrong Cartesian modes with it (internal modes were right). `imorph` is a Monte Carlo search in which a difference in the last digit changes the path: with 4 MKL threads the final RMSD is 6.98 A against 6.96 A (CA) and 10.24 A against 10.13 A (heavy atoms). The last digits of `imode` also depend on the number of threads; set `OMP_NUM_THREADS` to repeat a run. The golden hashes are for g++ only. The shipped Intel binaries (rebuilt on 2026-12-30) need GLIBC 2.38 and, except `rmsd`, the MKL 2026 libraries (`libmkl_*.so.3`). The extra tools `defprot` and `isearch` link with `-static`, so they need the static MKL libraries (and `libarpack.a` for `defprot`), which that environment lacks; without `-static` they link.

## Tests

```bash
ctest --test-dir build
```

or run the golden harness directly:

```bash
tests/golden/check.sh
```

`tests/golden/run_suites.sh` runs fixed commands with fixed seeds against the `*_gcc` binaries in `bin/`, on the inputs that are in the repository, and leaves each case's outputs in `<work>/out/<case>/`: `imode`, `imove`, `imc` and `imodview` on `imod_test/1ab3.pdb` (case `imod`); the same three on the K-matrix path (`--convert 0`, `--mov 0`) and on the V/W-array path (`--convert 1`, `--mov 1`) at `-m 0`, `-m 2` and `-m 3` (case `imodVW`, where each `_vw` output must hash like its `_k` twin); `imorph` from `imorph_test/1oel.pdb` to `1aon.pdb` with the CA model and with the heavy-atom model (cases `imorphCA` and `imorphHA`); and the ilmode examples of <a href="#ilmode">the ilmode section</a> on `ilmode_test/3hsz.pdb`, `3ht0.pdb` and `4ake.pdb` (case `ilmode`). `hash_outputs.sh` then removes the text that changes between runs (wall-clock timings, absolute paths, and the seed `imode` records in its `.log`) and hashes every remaining file with SHA-256. `check.sh` compares that manifest with `tests/golden/expected.sha256`, which holds 103 outputs: `imod` 19, `imodVW` 56, `imorphCA` 4, `imorphHA` 4, `ilmode` 20. `ctest` runs the same check (test `golden`) plus the `ilmode_loop_motion` smoke test. See [tests/golden/README.md](tests/golden/README.md) for where each hash came from and what it does not cover.

Two things to know about the harness. It reads `bin/`, not the build tree, so a build configured with `-DIMOD_BIN_DIR=<dir>` is not what `check.sh` tests. And the count it prints is not self-policing: the case list is derived from the outputs actually produced, so a suite producing no files would silently shrink it, and 13 of the 103 expected hashes are of empty files (4 are ilmode's `*_final.pdb`, which it leaves empty when no final model is written, and 9 are `imode`'s `.log`). A future hardening step would assert the produced manifest size against `expected.sha256`; the scripts themselves are pre-existing and were left untouched.

The hashes hold for the `*_gcc` binaries (GCC 13, reference BLAS/LAPACK, ARPACK, FFTW3, x86-64). Other compilers, flags or math libraries change floating-point results, the Intel flavor among them, so they need their own manifest: run the suites, inspect the outputs, then regenerate it with `hash_outputs.sh <out_dir> | LC_ALL=C sort -k2 > expected.sha256`.

<a name="iMOD_guide"></a>
## iMOD user guide
Here we give a brief overview of the necessary commands to use iMOD, but we strongly encourage to follow the tutorials. Right now, there are four different executables:
<ul>
<li><a href="#iMODE">iMODE</a> to obtain IC Normal Modes.</li>
<li><a href="#iMOVE">iMOVE</a> to animate IC Normal Modes.</li>
<li><a href="#iMODVIEW">iMODVIEW</a> to visualize Normal Modes.</li>
<li><a href="#iMC">iMC</a> to perform a Monte-Carlo simulation.</li>
</ul>
This user guide describes the usage of these iMOD components.

<a name="iMODE"></a>
### iMODE - obtaining IC Normal Modes

To obtain the IC modes, enter the following command at the prompt.

```
> imode <pdb>
```
where:
<table class="text" style="width: 550px;" border="0" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="85">pdb</td>
<td>PDB input file (required)</td>
</tr>
</tbody>
</table>
<p>The default output is:</p>
<ul>
<li><i>imode.log </i>--&gt; Log-file.</li>
<li><i>imode_model.pdb </i>--&gt; Used PDB model.</li>
<li><i><b>imode_ic.evec </b></i>--&gt; IC Normal modes file.</li>
</ul>
<p>To enable deformability computations use the −d option. In this case, additional files will be saved:</p>
<ul>
<li><i>imode_def.pdb </i>--&gt; PDB file with deformability data in B-factor column.</li>
<li><i>imode_mob.pdb </i>--&gt; PDB file with mobility data in B-factor column.</li>
<li><i>imode_defmob.txt </i>--&gt; Plain text file with deformabiliy, mobility and B-factor data.</li>
</ul>

#### Basic Options

Just add the following basic options to customize the IC modes generation after the minimum command line shown above.</p>
<table class="text" style="width: 550px;" border="2" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="80">−h</td>
<td>Displays usage information and exits.</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−m &lt;int&gt;</td>
<td>Coarse-Grained model: 0=CA, 1=C5, 2=Heavy-Atom (default=2).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−o &lt;string&gt;</td>
<td>Output files basename (default=imode).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">-d</td>
<td>Turn on deformability calculations (default=disabled).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">-r &lt;float&gt;</td>
<td>Randomly fixed ratio of Dihedral Coordinates (default=disabled).<br /> Example: 0.7 = 70% of dihedrals will be randomly removed.<br /> Rotational/translational coordinates always mobile.</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">-f &lt;string&gt;</td>
<td>ASCII file defining the ICs to be fixed with the format:<br />
<p>Protein: "n phi chi psi"<br /> NAcid: "n alpha beta gamma chi epsilon zeta"<br /> Inter-chain: "n 6D"</p>
<p>Where "n" is the residue index (0,1,..) and the coordinate name (phi, psi, etc...) can be set to 0(fixed) or 1(mobile). Each one of the 6 inter-chain variables should be specified on separate lines in the following order: x,y,z,Rx,Ry,Rz. Note "n" is just the sequential residue index (starting with 0) and NOT the PDB's residue index.</p>
<p>A demo file can be generated using the --save_fixfile option.</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">-P &lt;int&gt;</td>
<td>Pairwise interaction potential: (default=0)<br />
<p>0= Sigmoid function (= k/(1+(x/x0)^p), if x &lt; c, else k=0).<br /> 1= Tirion's cutoff (= k, if x &lt; c, else k=0).<br /> 2= Hinsen's function.<br /> 3= Topology &amp; Secondary Structure (--func is mandatory).<br /> 4= edNMA formalism (CA-model only).</p>
<p>By default an extra torsional potential will be added.</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">-K &lt;string&gt;</td>
<td>Force constants ASCII file with 3 cols.: <br /> Where <i> are the corresponding atomic indices (1,2,...)<br /> A demo file can be generated using --save_Kfile option.</i></td>
</tr>
<tr>
<td bgcolor="#f0f0f0">-n &lt;int/float&gt;</td>
<td>Used modes range, either number [1,N] &lt;integer&gt;, or ratio [0,1) &lt;float&gt; (default=20).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">-x</td>
<td>Considers first CHI dihedral angle (default=disabled).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">-S &lt;string&gt;</td>
<td>All dihedral coordinates with a given secondary structure (SS) will be removed (see --ss).<br /> Example: "HE" will fix the dihedrals corresponding to alpha-helices and beta-sheets.</td>
</tr>
</tbody>
</table>

#### Advanced options

<p>Only for real expert users!</p>
<pre>   --ss &lt;string&gt;
      Secondary Structure ASCII file with 2 cols.: &lt;n&gt; &lt;char&gt;
     Where &lt;n&gt; is the corresponding residue index (0,1,...), and &lt;char&gt; is
     the single character SS identifier. By default SS will be computed
     internally (H=helix, E=strand, C=coil). 
   --save_fixfile
      Save fixation file as &lt;basename.fix&gt; (to be used with -r or -S
     options; otherwise a fully mobile file will be generated)
     (default=disabled). 
   --save_cart
      Save Cartesian modes as &lt;basename_cart.evec&gt; (default=disabled) 
   --save_wcart
      Save Mass-weighted Cartesian modes as &lt;basename_wcart.evec&gt;
     (default=disabled). 
   --save_Kfile
      Save atom-pairwise force constants file as &lt;basename_Kfile.dat&gt; (to
     be used with -K option) (default=disabled).
   --save_SSfile
      Save secondary structure file as &lt;basename.ss&gt; (to be used with -S or
     -P=2 options) (default=disabled). 
   --save_covar
      Saves the predicted covariance matrix at selected Temperature in
     binary packed storage format as &lt;basename_covar.evec&gt;. If --save_wcart
     selected, then mass-weighted covariance matrix will be computed
     instead (default=disabled). 
   --k0_c &lt;float&gt;
      Sigmoid function distance cutoff (default=10A). 
   --k0_k &lt;float&gt;
      Sigmoid function stiffness constant (default=1.0). 
   --k0_x0 &lt;float&gt;
      Sigmoid function inflexion point (default=3.8A). 
   --k0_p &lt;float&gt;
      Sigmoid function power term (default=6). 
   --k1_c &lt;float&gt;
      Tirion's method distance cutoff (default=10A). 
   --k1_k &lt;float&gt;
      Tirion's method stiffness constant (default=1.0). 
   --k2_c &lt;float&gt;
      Non-bonding distance cutoff applied to --func option (default=10A). 
   --nomodel
      Disables PDB model building. Warning: introduced PDB model must match
     the CG selected with the -m option: imode's *_model.pdb, or *_ncac.pdb
     with -m 0 (default=disabled). 
   --nomass
      Disables mass weighting (default=disabled). 
   --notors
      Disables extra torsional potential (default=disabled). 
   --norm
      Enables (norm=1) eigenvector normalization. Note this does not change
     vector direction (default=disabled). 
   --func &lt;string&gt;
      ASCII file defining the force constant functions to be applied
     according to Topology and/or Secondary Structure. The 5 cols. format
     is: &lt;SS&gt; &lt;t&gt; &lt;k&gt; &lt;x0&gt; &lt;pow&gt;
     Where &lt;SS&gt; is the two character pairwise interaction identifier, &lt;t&gt;
     is the topology, and &lt;k&gt;,&lt;x0&gt;,&lt;pow&gt; are the corresponding sigmoid
     function parameters (see -P option). If --ss is not specified, the XX 
     pairwise interaction identifier must be introduced. This way, only 
     topologies will be considered. If &lt;t&gt; is "-1", any previously 
     not-matched topology will be considered.
   --model_out &lt;int&gt;
      Output Coarse-Graining model: 0=CA, 1=C5, 2=Heavy-Atom
     (default=disabled). 
   --chi_out
      Considers first CHI dihedral angle in output modes
     (default=disabled). 
   --save_covar_out
      Computes and Saves the predicted covariance matrix for the output
     model at selected Temperature in binary packed storage format as
     &lt;basename_covarf.evec&gt;. If --save_wcart selected, then mass-weighted
     covariance matrix will be computed instead (default=disabled). 
   -T &lt;double&gt;,  --temperature &lt;double&gt;
      Temperature [K] for covariance matrix computation (default=300). 
   --seed &lt;unsigned&gt;
      Pre-define the random number generator SEED (Mersenne Twister)
     (default=random-seed from /dev/urandom) 
   --verb &lt;int&gt;
      Verbose level (0=low, 1=medium, 2=high) (default=0).
   --,  --ignore_rest
      Ignores the rest of the labeled arguments following this flag. 
   -v,  --version
      Displays version information and exits. 
   -h,  --help
      Displays usage information and exits. <br /><br /></pre>
      
<a name="iMOVE"></a>
### iMOVE - animating IC normal modes

To show the vibrational motion of a given mode, just enter the following command at the prompt:
```
>imove <in_pdb> <ptraj> <out_pdb> <int>
```
where:
<table class="text" border="2" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="85">&lt;in_pdb&gt;</td>
<td>PDB input file. (required)</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">&lt;ptraj&gt;</td>
<td>Normal Modes input file name (.evec). (required)</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">&lt;out_pdb&gt;</td>
<td>Output Multi-PDB file. (required)</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">&lt;int&gt;</td>
<td>Mode number to be moved (1,2,...,size). (required)</td>
</tr>
</tbody>
</table>
<p>The unique output is the Multi-PDB file named &lt;out_pdb&gt;</p>

#### Basic Options

In this section, the basic options to customize animations are detailed.
<table class="text" style="width: 550px;" border="2" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="80">−h</td>
<td>Displays usage information and exits.</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−m &lt;int&gt;</td>
<td>Coarse-Graining model: 0=CA, 1=C5, 2=Heavy-Atom, 3=NCAC, 4=CA-only (default=2).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−x</td>
<td>Considers first CHI dihedral angle (default=disabled).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−c &lt;int&gt;</td>
<td>Number of conformations generated (default=11). It should be an odd number!</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−a &lt;float&gt;</td>
<td>Amplitude linear factor to scale motion (default=2).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−T &lt;float&gt;</td>
<td>Temperature [K] (default=300).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−f &lt;string&gt;</td>
<td>Input ASCII file defining the ICs that were fixed during NMA (default=disabled). If modes were computed removing arbitrary ICs, the user must introduce here the file generated by iMode's --save_fixfile option.</td>
</tr>
</tbody>
</table>

#### Advanced options

Only for real expert users!
<pre>   --cart
      Mandatory if Cartesian modes are supplied, otherwise moving in
     Internal Coordinates (default=disabled). 
   --model_out &lt;int&gt;
      Output Coarse-Graining model: 0=CA, 1=C5, 2=Heavy-Atom. The default
     output model will be that selected with the -m option. 
   --xtc
      Saves the trajectory as a GROMACS .xtc file, plus a one-model PDB with
     the atom names (*_top.pdb), instead of a Multi-PDB (default=disabled).
     An output name ended in .xtc enables it too. 
   --linear
      Enables linear motion instead of sinusoidal bounce
     (default=disabled). 
   --mov &lt;int&gt;
      Motion Type (default=2): 0=K-matrix, 1=V/W-arrays, 2=Simple-Rotations
     , 3=Linear (if Cartesian modes). 
   --chi_out
      Considers first CHI dihedral angle in output models
     (default=disabled) (DEVELOPER's). 
   --fixIC &lt;string&gt;
      Plain-text file defining the fixed Internal Coordinates. Each line
     will contain the index (0,1,...) of the ICs to be removed
     (DEVELOPER's). 
   --,  --ignore_rest
      Ignores the rest of the labeled arguments following this flag. 
   -v,  --version
      Displays version information and exits. 
</pre>

#### Deformability and flexibility in internal coordinates (`--flex`)

`imode <pdb> --flex` writes `<name>_flex.txt`, and the two normalized values as B-factors in `<name>_flex1.pdb` and `<name>_flex2.pdb`. With &Sigma; = H<sup>-1</sup>, the covariance of the dihedral angles:

- `DEF` (order 1) is the sum of the variances of the backbone dihedrals of the residue: var(&phi;) + var(&psi;), the diagonal of &Sigma;.
- `FLEX` (order 2) is the variance of their change to the next residue of the chain: var(&phi;<sub>i+1</sub> - &phi;<sub>i</sub>) + var(&psi;<sub>i+1</sub> - &psi;<sub>i</sub>).

Units are rad<sup>2</sup> times KbT. &Sigma; is the inverse of the Hessian, so every mode is included whatever `-n` is, and the result does not depend on the masses. With `--inevec` there is no Hessian and the modes of the file are used. Frozen dihedrals (fixed ones, and the &phi; of proline) have no variance. `-d` still gives the older Cartesian deformability.

<a name="xtctool"></a>
### xtctool - archive multi-model PDB files as .xtc

```
xtctool_gcc movie.pdb movie.xtc     # writes movie.xtc and movie_top.pdb
xtctool_gcc movie.xtc movie.pdb     # restores the multi-model PDB from both
```

An `.xtc` (GROMACS) holds only coordinates; the rest of the PDB is kept once, in `movie_top.pdb`, so **keep both files**. The coordinates are stored at 0.001 A, the resolution of a PDB. The `.xtc` is read back and compared with the PDB before it gets its name, and the program says whether the original can be restored byte by byte. It never deletes the original. `-p 1000` stores 0.01 A, as GROMACS does. The models must differ only in their coordinates; `--force` accepts other differences and keeps those of the first model. With `-t any.pdb` it converts the `.xtc` of other programs.

`imove`, `imc`, `imorph`, `ilmode` and `isearch` (and `imodfit`, `pcatool` and `rcd` in their repositories) write this format directly with `--xtc`, frame by frame and without a Multi-PDB: `<name>.xtc` and, from the first frame, `<name>_top.pdb`. VMD, PyMOL, MDAnalysis and mdtraj open the pair; `xtctool` gives the Multi-PDB back.

<a name="iMODVIEW"></a>
### iMODVIEW - normal modes visualization

An alternative way to visualize a normal mode motion is the arrow representation. To this end type:
```
>imodview <pdb> <ptraj/Kfile> <filename>
```
<p>where:</p>
<table class="text" border="2" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="85">&lt;pdb&gt;</td>
<td>PDB input file. Warning: This model must match exactly the one used in modes computation. (required)</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">&lt;ptraj/Kfile&gt;</td>
<td>Input eigenvectors file (ptraj). Warning: Only Cartesian modes allowed.</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">&lt;filename&gt;</td>
<td>Output VMD file. (required)</td>
</tr>
</tbody>
</table>
<p>The unique output file (&lt;filename&gt;) can be loaded into VMD using the following command in VMD's terminal:</p>
<pre>source &lt;filename&gt;
</pre>

#### Basic Options

In this section, the basic options to customize mode visualization are detailed.
<table class="text" style="width: 550px;" border="2" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="80">−h</td>
<td>Displays usage information and exits.</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−n &lt;int&gt;</td>
<td>Normal Mode index (1,2,...,size) (default=1)</td>
</tr>
</tbody>
</table>

#### Advanced options

<p>Only for real expert users!</p>
<pre>   --color &lt;string&gt;
      Set color. All VMD colors available (default=white). 
   --op &lt;int&gt;&gt;
      Sets the operation method, 1=arrows, 2=springs (default=1). 
   --max &lt;float&gt;&gt;
      Maximum arrow length [A] (default=10). 
   --thick &lt;float&gt;
      Arrow/spring thickness factor (default=0.05). 
   --level &lt;int&gt;
      Sets the averaging level to compute arrows, 0=atoms, 1=residues,
     2=segments, 3=chains (default=0). 
   --pthr &lt;float&gt;
      Minimum percentual amplitude (from maximum) to show arrows
     (default=0, all arrows). 
   --kthr &lt;float&gt;
      Only those springs with force constants above this threshold will be
     shown (default=disabled). 
   --kthr2 &lt;float&gt;
      Only those springs with force constants below this threshold will be
     shown (default=disabled). 
   --,  --ignore_rest
      Ignores the rest of the labeled arguments following this flag. 
   -v,  --version
      Displays version information and exits. <br />
</pre>

<a name="iMC"></a>
### iMC - performing Monte-Carlo simulations

To carry out a basic Monte-Carlo simulation, enter the following command at the prompt:
```
>imc <pdb>; <ptraj>
```
where:
<table class="text" border="2" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="85">&lt;pdb&gt;</td>
<td>PDB input file. (required)</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">&lt;ptraj&gt;</td>
<td>Normal modes input file (.evec), either from NMA or PCA. (required)</td>
</tr>
</tbody>
</table>
<p>The default output trajectory will be named <b>imc.pdb</b></p>

#### Basic Options

In this section, the basic options to customize trajectories are detailed.
<table class="text" style="width: 550px;" border="2" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="80">−h</td>
<td>Displays usage information and exits</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−m &lt;int&gt;</td>
<td>Input Coarse-Graining model: 0=CA, 1=C5, 2=Heavy-Atom (default=2).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−o &lt;string&gt;</td>
<td>Output files basename. (default=imc)</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−f &lt;string&gt;</td>
<td>Input ASCII file defining the ICs that were fixed during NMA (default=disabled). If modes were computed removing arbitrary ICs, the user must introduce here the file generated by iMode's --save_fixfile option.</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−p &lt;int&gt;</td>
<td>Finds the optimal energy/stiffness scaling factor to obtain the desired average RMSD (Å) from the initial model (default=disabled).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−−Rg &lt;float&gt;</td>
<td>Filter models by target radius of gyration (default=disabled).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−n &lt;int&gt;</td>
<td>Number of eigenvectors to be employed, either number [1,N] &lt;integer&gt;, or ratio from maximum available [0,1) &lt;float&gt; (default=5).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−c &lt;int&gt;</td>
<td>Number of output conformations (default= 100).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−E &lt;float&gt;</td>
<td>Energy/Stiffness scaling factor (mode energy will be multiplied by this value) (default=1.0).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−i &lt;int&gt;</td>
<td>Number of MC iterations per output structure (default=1000).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−x</td>
<td>Considers first CHI dihedral angle (default=disabled).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−T &lt;float&gt;</td>
<td>Temperature [K] (default=300).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−a &lt;float&gt;</td>
<td>Amplitude linear factor to scale motion (default=1).</td>
</tr>
</tbody>
</table>

#### Advanced options

<pre>   --thr &lt;float&gt;
      Enable filtering by absolute tolerance (default=disabled). 
   --Rmsd &lt;float&gt;
      Filter models by target RMSD (default=disabled). 
   --otraj &lt;int&gt;
      Output trajectory format: 0-Normal-Mode, 1-Multi-PDB, 2-AMBER
     (default=1). 
   --xtc
      Saves the trajectory as a GROMACS .xtc file, plus a one-model PDB with
     the atom names (*_top.pdb), instead of a Multi-PDB (default=disabled). 
   --cart
      Mandatory if Cartesian modes are supplied, otherwise moving in
     Internal Coordinates (default=disabled). 
   --seed &lt;unsigned int&gt;
      Set the random number generator SEED (Mersenne Twister)
     (default=random-seed from /dev/urandom). 
   --nomodel
      Disables PDB model building. Warning: introduced PDB model must match
     the CG selected with the -m option: imode's *_model.pdb, or *_ncac.pdb
     with -m 0 (default=disabled). 
   --include_first
      Includes input model as first frame in the Multi-PDB trajectory
     (default=disabled). 
   --var
      Input eigenvalues will be considered as variance (pca), otherwise the
     will be force constants (nma) (default=false). 
   --unweight
      Un-mass-weights the input vectors (default=false). The Mass-weighted
     modes (wcart) will be converted into Cartesian coordiantes (cart)
     (DEVELOPER's). 
   --optf &lt;float&gt;
      Factor to scale the optimal energy/stiffness factor
     (default=disabled) (DEVELOPER's). 
   --rfact &lt;float&gt;
      Agressivity factor (default=7.778) (DEVELOPER's). 
   --mov &lt;int&gt;
      Motion Type (default=2): 0=K-matrix, 1=V/W-arrays, 2=Simple-Rotations
     , 3=Linear (if Cartesian modes) (DEVELOPER's). 
   --fixIC &lt;string&gt;
      Plain-text file defining the fixed Internal Coordinates. Each line
     will contain the index (0,1,...) of the ICs to be removed
     (DEVELOPER's). 
   --verb
      Enables verbose. 
   --,  --ignore_rest
      Ignores the rest of the labeled arguments following this flag. 
   -v,  --version
      Displays version information and exits. <br /><br /></pre>


<a name="iMORPH"></a>
## iMORPH - morphing between two conformations

iMORPH generates a plausible continuous trajectory between two given conformations using NMA in internal coordinates. It works on proteins, nucleic acids and rigid ligands at several coarse-graining levels. The coarse-grained models, potentials and IC-fixing options are those of iMOD, described in the <a href="TUTORIAL.md#iMOD_tutorial">iMOD tutorial</a>.

#### Reference

- López-Blanco JR, Garzón JI, Chacón P. (2011). iMod: multipurpose normal mode analysis in internal coordinates. Bioinformatics. 27 (20): 2843-2850.<a href="http://www.ncbi.nlm.nih.gov/pubmed/21873636"><img src="https://chaconlab.org/images/publications/pubmed.jpg" alt="" align="top" border="0" /></a><a href="https://chaconlab.org/PDF/Bioinformatics2011.pdf"><img src="https://chaconlab.org/images/publications/acrobaticon4.gif" alt="" border="0" /></a>

#### Quick test
```
cd imorph_test
../bin/imorph_gcc 1oel.pdb 1aon.pdb -m 0 -o test
```
Morphs the GroEL subunit from the closed (1oel) to the open (1aon) conformation with a CA model. The trajectory is written to `test_movie.pdb` and the per-iteration RMSD to `test_score.txt`.

#### Usage


To generate a plausible continuous trajectory between two given conformations enter the following command at the prompt.
```
imorph <initial_pdb> <target_pdb>
```
where:
<table class="text" style="width: 550px;" border="0" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="85">initial_pdb</td>
<td>Initial PDB file. (required)</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">target_pdb</td>
<td>Target PDB file. (required)</td>
</tr>
</tbody>
</table>
<p>The trajectory movie will be automatically named <b>imorph_movie.pdb</b></p>

#### Basic Options

In this section, the basic options to customize your morphing are detailed. Just add them after the minimal command shown above.
<table class="text" style="width: 550px;" border="2" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td bgcolor="#f0f0f0" width="80">−h</td>
<td>Displays usage information and exits</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−m &lt;int&gt;</td>
<td>Coarse-Grained model: 0=CA, 1=C5, 2=Heavy-Atom (default=2).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−o &lt;string&gt;</td>
<td>Output files basename (default=imorph).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−F</td>
<td>Enables full-atom output models (default=disabled).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−r &lt;float&gt;</td>
<td>Randomly fixed ratio of Dihedral Coordinates (default=disabled).<br /> Example: 0.7 = 70% of dihedrals will be randomly removed.<br /> Rotational/translational coordinates always mobile.</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">-f &lt;string&gt;</td>
<td>ASCII file defining the ICs to be fixed with the format:<br />
<p>Protein: "n phi chi psi"<br /> NAcid: "n alpha beta gamma chi epsilon zeta"<br /> Inter-chain: "n 6D"</p>
<p>Where "n" is the residue index (0,1,..) and the coordinate name (phi, psi, etc...) can be set to 0(fixed) or 1(mobile). Each one of the 6 inter-chain variables should be specified on separate lines in the following order: x,y,z,Rx,Ry,Rz. Note "n" is just the sequential residue index (starting with 0) and NOT the PDB's residue index.</p>
<p>A demo file can be generated using the --save_fixfile option.</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">-P &lt;int&gt;</td>
<td>Pairwise interaction potential: (default=0)<br />
<p>0= Sigmoid function (= k/(1+(x/x0)^p), if x &lt; c, else k=0).<br /> 1= Tirion's cutoff (= k, if x &lt; c, else k=0).<br /> 2= Hinsen's function.<br /> 3= Topology &amp; Secondary Structure (--func is mandatory).<br /> 4= edNMA formalism (CA-model only).</p>
<p>By default an extra torsional potential will be added.</p>
</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−i &lt;int&gt;</td>
<td>Maximum number of iterations (default=100000).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−n &lt;int/float&gt;</td>
<td>Used modes range, either number [1,N] &lt;integer&gt;, or ratio [0,1) &lt;float&gt; (default=0.1). In any case, the value of --addnevs option will be added.</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−x</td>
<td>Considers first CHI dihedral angle (default=disabled).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−s &lt;float&gt;</td>
<td>Initial amplitude applied to the merge displacement (default=5).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−e &lt;int/float&gt;</td>
<td>Excited modes range, either number [1,nevs] &lt;integer&gt;, or ratio [0,1) &lt;float&gt; (default=0.1).</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−R &lt;float&gt;</td>
<td>Randomly fixed ratio of Internal Coordinates (default=disabled).<br /> Example: 0.7 = 70% of IC will be randomly fixed.</td>
</tr>
<tr>
<td bgcolor="#f0f0f0">−S &lt;string&gt;</td>
<td>All dihedral coordinates with a given secondary structure (SS) will be removed (see --ss). Ex: "HE" will fix the dihedrals corresponding to alpha-helices and beta-sheets.</td>
</tr>
</tbody>
</table>

#### Advanced options

<p>Only for real expert users!</p>
<pre>   --ss &lt;string&gt;
      Secondary Structure ASCII file with 2 cols.: &lt;n&gt; &lt;char&gt;
     Where &lt;n&gt; is the corresponding residue index (0,1,...), and &lt;char&gt; is
     the single character SS identifier. By default SS will be computed
     internally (H=helix, E=strand, C=coil). 
   --conv &lt;double&gt;
      Convergence RMSD threshold (default=0.01Å). 
   --conv_win &lt;int&gt;
      Window length (number of iterations) to estimate convergence
     (default=1000). 
   --delta_save &lt;float&gt;
      RMSD increment to save a new trajectory frame (default=0.5Å). If a
     negative integer value is introduced, a new frame will be saved each
     --delta_save iterations. 
   --k0_c &lt;float&gt;
      Sigmoid function distance cutoff (default=10Å). 
   --k0_k &lt;float&gt;
      Sigmoid function stiffness constant (default=1.0). 
   --k0_x0 &lt;float&gt;
      Sigmoid function inflexion point (default=3.8Å). 
   --k0_p &lt;float&gt;
      Sigmoid function power term (default=6). 
   --k1_c &lt;float&gt;
      Tirion's method distance cutoff (default=10Å). 
   --k1_k &lt;float&gt;
      Tirion's method stiffness constant (default=1.0). 
   --k2_c &lt;float&gt;
      Non-bonding distance cutoff applied to --func option (default=10Å). 
   --func &lt;string&gt;
      ASCII file defining the force constant functions to be applied
     according to Topology and/or Secondary Structure. The 5 cols. format
     is: &lt;SS&gt; &lt;t&gt; &lt;k&gt; &lt;x0&gt; &lt;pow&gt;
     Where &lt;SS&gt; is the two character pairwise interaction identifier, &lt;t&gt;
     is the topology, and &lt;k&gt;,&lt;x0&gt;,&lt;pow&gt; are the corresponding sigmoid
     function parameters. If --ss is not specified, the XX pairwise
     interaction identifier must be introduced. This way, only topologies
     will be considered. If &lt;t&gt; is "-1", any previously not-matched
     topology will be considered. 
   --rediag &lt;float&gt;
      RMSD to trigger NMA (default=0.1Å). 
   --morepdbs
      Saves initial (basename_model.pdb) and final (basename_fitted.pdb)
     models. If the -F option is enabled, the fitted CG-model
     (basename_fitCG.pdb) will be saved (default=disabled). 
   --morermsds
      Enables C-alpha RMSD computation (default=disabled). 
   --notraj
      Disables Multi-PDB trajectory movie output (default=disabled). 
   --xtc
      Saves the trajectory as a GROMACS .xtc file, plus a one-model PDB with
     the atom names (*_top.pdb), instead of a Multi-PDB (default=disabled). 
   --nomodel
      Disables PDB model building. Warning: introduced PDB model must match
     the CG selected with the -m option: imode's *_model.pdb, or *_ncac.pdb
     with -m 0 (default=disabled). 
   --nomass
      Disables mass weighting (default=disabled). 
   --notors
      Disables extra torsional potential (default=disabled). 
   --nowrmsd
      Disables Gaussian weighted RMSD (default=disabled). 
   --prob &lt;string&gt;
      Normal mode selection probabitity. Each one of the --nex modes will
     be selected and merged from the --nevs subset according to the
     following probabilities (p): (default=var)
     	plain: constant probability
     	var: proportional to the i-th mode variance, p(i)=
     1/eigenvalue(i)
     	line: lineally decreasing probability, p(i)= 1-i/nevs 
   --addnevs &lt;int&gt;
      Increases --nevs value by --addnevs (default=10). 
   --step2 &lt;float&gt;
      Final amplitude applied to excited modes (amplitude will decrease
     linearly from --step to --step2) (default=step/10). 
   --rand_step
      Random amplitude selection between --step and --step2
     (default=disabled). 
   --nex2 &lt;int&gt;
      Final number of excited eigenvectors, either number [1,nevs]
     &lt;integer&gt;, or ratio [0,1) &lt;float&gt;. Number of excited modes will change
     linearly from --nevs to --nevs2 (default=disabled). 
   --rand_excited
      Random number of excited modes between --nex and --nex2
     (default=disabled). 
   --noscv
      Disable the Scaling Collective Variable method (default=disabled). 
   --norand_weight
      Disables random excited modes weighting (default=disabled). 
   --wrmsd &lt;float&gt;
      Sets the RMSD weighting factor for model alignment. The range is
     [0:1], 0=maximum-weighting 1=no-weighting (default=0). 
   --seed &lt;unsigned int&gt;
      Set the random number generator seed (Mersenne Twister)
     (default=random-seed from /dev/urandom). 
   --time
      Enable clocks (default=disabled). 
   --verb &lt;int&gt;
      Verbose level (0=low, 1=medium, 2=high) (default=0). 
   --,  --ignore_rest
      Ignores the rest of the labeled arguments following this flag. 
   -v,  --version
      Displays version information and exits. 
</pre>

<a name="ilmode"></a>
## ilmode - loop motion and morphing

Moving closed loops with Normal Mode Analysis with constraints in internal coordinates: local normal mode analysis for fast loop conformational sampling.

#### Reference

- López-Blanco JR, Dehouck Y, Bastolla U, Chacón P. (2022). Local normal mode analysis for fast loop conformational sampling. J. Chem. Inf. Model. 62 (18): 4561-4568. [doi:10.1021/acs.jcim.2c00870](https://pubs.acs.org/doi/10.1021/acs.jcim.2c00870)

### Sampling 

Run the examples from `ilmode_test/` with `../bin/ilmode_gcc` (prebuilt, or rebuilt as described in <a href="#quick-start">Quick start</a>):

Move a closed-loop along a given mode direction till reach a give rmsd from the inital conformation: 
<pre>
../bin/ilmode_gcc 3hsz.pdb  81 93 --chain A -i 1 -o _mod1F -m 2 -s 0 -a  1  --rmsd 3.0 --drmsd 0.25 
../bin/ilmode_gcc 3hsz.pdb  81 93 --chain A -i 1 -o _mod1B -m 2 -s 0 -a -1  --rmsd 3.0 --drmsd 0.25   
./renum_tr.pl 3hsz_mod1F_traj.pdb 3hsz_mod1B_traj.pdb > 3hsz_mod1.pdb
</pre>
The first command moves forward (-a 1) the 81-93 loop until the rmsd from the initial position is > 3.0 Å (--rmsd 3.0). Every 0.25Å away(--drmsd 0.25) from the initial pose the moved loop coordinates are saved in the 3hsz_mod1F_traj.pdb trajectory file.  The second command does the same but backward, and the final one generates a forward-backward trajectory like this: 
 
<video  width="320px" height="175px"  src="https://user-images.githubusercontent.com/19269061/141765600-329048b6-d184-4ae3-ba90-5e459d7ad189.mp4" autoplay="true" loop="true" controls="controls" >
  </video>

Note how the loop closure is fully maintained despite the large motion. Please, activate the loop option for a better display (right-click on the play icon). 
Here there is another example with a different loop in which we compute all the modes:

<pre>
for ((i=1;i<=17;i++)); 
do
     echo "processing mode $i";
     ../bin/ilmode_gcc 3irs.pdb 66 76 --chain C -m 2 -i $i -a  1 -s 0  --rmsd 3.0 --drmsd 0.25 -o F >> log;
     ../bin/ilmode_gcc 3irs.pdb 66 76 --chain C -m 2 -i $i -a -1 -s 0  --rmsd 3.0 --drmsd 0.25 -o B >> log;
     ./renum_tr.pl   3irsF_traj.pdb  3irsB_traj.pdb > mode_$i.pdb     
done
 </pre>
 And here we display the corresponding results all together:   
 <video  width="320px" height="175px"  src="https://user-images.githubusercontent.com/19269061/141282242-ac69849d-3ceb-4241-8f11-fcdb0ab5c0a4.mp4" autoplay="true" loop="true" controls="controls" >
  </video>

Alternatively, to a single mode motion, you can move in the direction defined by a random contribution of all the modes (option -s 1):   
<pre>
../bin/ilmode_gcc 3hsz.pdb  81 93 --chain A -i 1 -o _allF -m 2 -s 1 -a  1  --rmsd 3.0 --drmsd 0.25 
../bin/ilmode_gcc 3hsz.pdb  81 93 --chain A -i 1 -o _allB -m 2 -s 1 -a -1  --rmsd 3.0 --drmsd 0.25
./renum_tr.pl 3hsz_allF_traj.pdb 3hsz_allB_traj.pdb > 3hsz_all.pdb
</pre>

Also with option -s 2 can move mutiple times (-nr times) in different random modal directions. For example to obtain only 10 conformations at 1.0Å apart from the original loop conformation use:   
<pre>
../bin/ilmode_gcc 3hsz.pdb  81 93 --chain A -i 1 -o _multiple -m 2 -s 2 -a -1  --rmsd 1.0  --nr 10 
</pre>
and you can do it at different Rmsd cutoffs, i.e,  1.0Å , 3.0Å , and,  6.0Å:  

--rmsd 1.0               |--rmsd 3.0                |--rmsd 6.0                 
:-------------------------:|:-------------------------:|:-------------------------:
![](assets/ilmode/rmsd1.jpg)  |  ![](assets/ilmode/rmsd2.jpg)  |  ![](assets/ilmode/rmsd3.jpg)  

finally, you can have in the trajectory file all the intermediate conformations by adding --drmsd <float> option.

../bin/ilmode_gcc 3hsz.pdb  81 93 --chain A -i 1 -o _multiple -m 2 -s 2 -a -1  --rmsd 3.0 --drmsd 0.25 --nr 10 

<img src="assets/ilmode/rmsd3b.jpg" alt="alt text" width="320">


Finally, there is no restriction in where to put the restraints and you can move any segment of the protein. Here we move the sub-domain of the adenylate kinase protein using:
<pre>
../bin/ilmode_gcc 4ake.pdb  109 162 --chain A -i 1 -o _mod1HF -m 2  -a  2  --rmsd 3.0 --drmsd 0.25  --seed 399495214
../bin/ilmode_gcc 4ake.pdb  109 162 --chain A -i 1 -o _mod1HB -m 2  -a -2  --rmsd 3.0 --drmsd 0.25  --seed 399495214
./renum_tr.pl 4ake_mod1HF_traj.pdb 4ake_mod1HB_traj.pdb >  4ake_mod1H.pdb
</pre>

<video    src="https://user-images.githubusercontent.com/19269061/174634120-5b46a68c-f27e-42dc-aeba-e95229addcc6.mp4" autoplay="true" loop="true" controls="controls" >
</video>


### Morphing

Here we model the transition between two loop conformations deviated 13.0Å away using only the local modes computed by our approach. To this end, the initial structure (3hsz.pdb) is iteratively deformed along the lowest modes while the root mean square deviation (RMSD) to a target structure (3ht0.pdb) is minimized. 

<pre>
../bin/ilmode_gcc 3hsz.pdb  81 93 --chain A -t 3ht0.pdb -m 2 --skip_missingatoms -a 1 -i 1  --drmsd 0.25  -x  -o  _morph
</pre>

Initial rmsd=13.0Å             | Trajectory               | Final   rmsd=1.0Å              
:-------------------------:|:-------------------------:|:-------------------------:
![](assets/ilmode/morphI.jpg)  | <video  width="320px" height="175px"  src="https://user-images.githubusercontent.com/19269061/141989128-c48c87b2-0a15-47b2-a560-0dbf5a3ee96e.mp4" autoplay="true" loop="true" controls="controls" > </video> |  ![](assets/ilmode/morphF.jpg)  

We have reached the target structure despite the only dihedral angles being moved. This and other examples illustrate the potential of this reduced loop-closed modal space for the conformational search. Here you can find another example:  

<pre>
../bin/ilmode_gcc 3irs.pdb  66 76 --chain C -t 3k4w.pdb -m 2 -a 1 --drmsd 0.25 -x  -o  _morph
</pre>

<a name="ilmode_data"></a>
### Directories and data

* [ilmode_test/](ilmode_test/) PDB coordinates for the examples above, and `renum_tr.pl`, which joins a forward and a backward trajectory.
* [src/ilmode/](src/ilmode/) Source code; it builds against chaconlib's `libnma`, `libpdb`, `libtools` and `chacon::cli`.
* [ilmode_benchmarks/morph/](ilmode_benchmarks/morph/) Highly variable loops benchmark observed in multiple stable conformations and compiled by Marks, C., et al. Sphinx: Merging knowledge-based and ab initio approaches to improve protein loop prediction. Bioinformatics 2017;33(9):1346-1353. This set includes 30 loops from 10 to 15 residues long. Each loop case is associated with an ensemble from 2 to 11 different conformations.
* [ilmode_benchmarks/REMD/](ilmode_benchmarks/REMD/) Benchmark set of 15 exposed and diverse loops employed to test loop predictions using Replica Exchange Molecular simulations (REMD) with RSFF2C force field (Feng, J.J., et al. Accurate Structure Prediction for Protein Loops Based on Molecular Dynamics Simulations with RSFF2C. J Chem Theory Comput 2021;17(7):4614-4628). These loops had a resolution of <2.0 Å, Rfactor < 0.3, sequence identity <20%, and an average B-factor <35. We extend the length of the loop one residue at both ends to minimize the deviations of the anchors found in the REMD simulations. The size of the loops ranges from 12 to 18 residues. The initial MD structures were prepared via implicit MD simulations at high temperatures to guarantee to be far away from the crystallographic ones (>10 Å). Trajectories (last microsecond), initial REMD structures, and the corresponding simulations were kindly provided by the authors, with structures already superimposed by the anchors.

**Git LFS.** The two benchmark sets in `ilmode_benchmarks/` (about 1.27 GB in 6,907 files) are stored with [Git LFS](https://git-lfs.com/); see `.gitattributes`. Install Git LFS before cloning (`git lfs install`), or a clone holds small text pointer files instead of the PDB and data files. To fetch them later in an existing clone: `git lfs pull`. To clone without them (code, binaries and test inputs only): `GIT_LFS_SKIP_SMUDGE=1 git clone ...`. The ilmode examples, the smoke test and the golden suite do not need them.

### Build and tests

ilmode is built by the repository's CMake build together with the other tools, as described in <a href="#quick-start">Quick start</a> and <a href="#build-options">Build options</a>: target `ilmode`, or the group target `ilmode_all`, giving `bin/ilmode_gcc` in the GCC flavor and `bin/ilmode` in the Intel one, with the compiler and linker flags of its former Eclipse `Release_gcc`/`Release_intel` makefiles. Of the dependencies in the Requirements table it needs LAPACK and BLAS only, not ARPACK or FFTW3. The GCC build no longer passes `-U_FORTIFY_SOURCE`, like every other target here (see the note in `CMakeLists.txt`). Under <a href="#tests">Tests</a>, `ctest` runs a smoke test on `ilmode_test/3hsz.pdb` (`ilmode_loop_motion`) and `tests/golden/check.sh` has an `ilmode` case of 20 outputs, the examples above at fixed seeds.

ilmode used to ship its own copies of `libnma`, `libpdb`, `libtools` and `cmdl`. It now builds against the shared libraries in chaconlib, which differ from those copies in printf format specifiers, memory-release fixes (`delete` instead of `free`, virtual destructors) and the width of hydrogen atom names (4-character names in `char atom_name[5]`, as in iMOD, instead of 5-character names in `char atom_name[6]`). With these libraries the golden `ilmode` suite gives the same 20 output hashes as the standalone ilmode build. The command-line parser is chaconlib's `chacon::cli` (upstream TCLAP 1.2.5, fetched at configure time); the option names and the help text are the ones ilmode has always printed.

ilmode is distributed under the NPOSL-3.0 license, kept in [LICENSE_ilmode](LICENSE_ilmode).

#### Funding
This work was supported by Spanish grants PID2019-109041GB-C21/AEI/10.13039/501100011033
