# Verification against the original programs

Checked on 2026-12-29 (rcd, FRODOCK and IMOD also on 2026-12-28). "Original" means the program built from the git main branch of this repository (or its shipped binary where the source cannot be built alone). The owner considers the refactor correct.

Original = git main "version 1.0" (2024-08-12), built with compile_imod.sh in a scratchpad clone (g++ wrapper -D_FORTIFY_SOURCE=0, lib/ created by hand; pcatool and nmatool compiled by hand with gcc because the original only has Intel makefiles). Same inputs and seeds as the HEAD runs.
- imode (ADK, HIV-1 protease, GroEL monomer, Onconase model 1; --dc 15 --save_cart --save_dcovar --save_covar_text --save_Kfile -d): eigenvalues identical, eigenvectors |cos| 1 with max diff 1e-12, model/def/mob PDB, Kfile, dcovar, defmob byte-identical.
- imorph ADK morph (4 seeds, -m 2): model, fitted, target, movie, rmsd byte-identical; imorph_reference.dih columns 9-12 hold uninitialised values (~3e15) in the original in 3 of 4 runs, HEAD prints 0.000; score.txt differs only in the TIME line.
- IMOD golden suite imod (imode, imove, imc, imodview): identical. imorphCA (imorph -m 0, 1oel to 1aon, seed 7, 3000 iterations) differs: the original depends on uninitialised heap (final RMSD after 600 iterations 12.83, 13.48, 14.30 with MALLOC_PERTURB_ 85, 165, off), HEAD does not (14.0866 always; 6.9587 vs original 7.0516 at 3000). The repo expected.sha256 for imorphCA matches HEAD, not the original. ilmode, inma, isearch have no original in main (not compared).
- iMODS server (public example jobs): ADK, HIV-1 protease, GroEL, Onconase (model 1; model 14 was the wrong pick): eigenvalues rel diff <= 1.2e-8, |cos| 1.000000, PDB identical. ADK morph post-fit RMSD 1.692-1.745 over 12 seeds vs server 1.7372 (server runs iMORPH v1.41, HEAD v1.9).
The owner considers the refactor correct.
