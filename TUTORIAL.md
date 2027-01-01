# Tutorials

<ul>
<li><a href="#iMOD_tutorial">iMOD</a>: coarse-grained levels, potential energy models, huge systems, fixing internal coordinates.</li>
<li><a href="#iMODFIT_tutorial">iMODFIT and iMORPH</a>: flexible fitting into EM maps, the 52-protein benchmark, and morphing a huge system.</li>
</ul>

<a name="iMOD_tutorial"></a>
## iMOD

### How are defined Coarse Grained (CG) levels?

The coarse-graining model representation determines the system mass distribution and the springs network. The available Coarse-Graining models for <b>proteins</b> are listed below:
<table style="background-color: white" border="2" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td width="252px"><img src="assets/CA_modelR_320.jpg" width="240" border="0" /></td>
<td width="300px" background="#f0f0f0"><b>Cα</b> (−m 0)<br /><br />Only Cα atoms accounting for whole residue mase are considered. This CG model has two extra atoms per chain, one N atom at the beginning and one C atom at the end.</td>
</tr>
<tr>
<td width="252px" bgcolor="white" ><img src="assets/3BB2R_modelR_320.jpg" width="240" border="0" /></td>
<td width="300px"  background="#f0f0f0"><b>3BB2R</b> (−m 1)<br /><br />There are five atoms per residue. Three represent the backbone: N, Cα and carbonylic C; and two represent the side chains: Cβ and a pseudo-atom (R) placed on the center of mass of the remaining side chain atoms. Note that Glycine and Alanine will be modeled by 3 and 4 atoms,respectively.</td>
</tr>
<tr>
<td width="252px" ><img src="assets/Fullatom_modelR_320.jpg" width="240" border="0" /></td>
<td width="300px"  bgcolor="#f0f0f0"><b>Full-atom</b> (−m 2, <i><b>default</b></i>)<br /><br />All heavy atoms are considered, each one accounting for its mass.</td>
</tr>
</tbody>
</table>

The next figures illustrate the appearance of the Cα and 3BB2R CG models:

<table class="text" style="width: 480px;" border="0" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td align="center"><b>Cα-model</b></td>
<td align="center"><b>3BB2R-model</b></td>
</tr>
<tr>
<td><img src="assets/1ab3CA_320.jpg" width="240" border="0" /></td>
<td><img src="assets/1ab33BB2R_320.jpg" width="240" border="0" /></td>
</tr>
</tbody>
</table>
On the left model, only Cα atoms (yellow) are considered. On the right, the 3BB2R model (right) has five atoms per residue: three representing the backbone (N, Cα and carbonylic C, in blue, yellow and cyan, respectively), and two representing the side chains (Cβ and a pseudo-atom placed on the center of mass of the remaining side chain, in cyan and red, respectively). 
At this moment, only the Full-atom representation is available for <b>nucleic acids</b>:</div>

<table class="text" style="width: 480px;" border="0" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td align="center"><b>RNA</b></td>
<td align="center"><b>DNA</b></td>
</tr>
<tr>
<td><img src="assets/RNA_model_320.jpg" width="240" border="0" /></td>
<td><img src="assets/DNA_model_320.jpg" width="240" border="0" /></td>
</tr>
</tbody>
</table>
</div>
</td>
</tr>
</tbody>
</table>

To choose the desired CG model -m option must be added to the basic command followed by the model identifier. The basename option (-o) will be used to avoid overwriting previous results.
```
[Ca]   > imode 1ab3.pdb -m 0 -o imodeCA
[3BB2R]> imode 1ab3.pdb -m 1 -o imode3BB2R
```
<p>In <b>Ca</b> case, an extra file is produced: <b>imodeCA_ncac.pdb</b>. This PDB file is just a standard PDB containing the coordinates of backbone nitrogen (N), alpha (Ca), and carbonylic carbons (C), i.e. those atoms needed to define the f and ? dihedral angles. This is the <b>minimum required structure to use our Ca model</b>. A structure with only Ca atoms will not work. In this case, external software to generate backbone N and C atoms is mandatory.
  
To animate these modes, the CG model introduced to iMOVE should be the same one used in iMODE:
```
[Ca]   > imove imodeCA_ncac.pdb imodeCA_ic.evec imoveCA_1.pdb 1 -m 0 -a 0.4
[3BB2R]> imove 1ab3.pdb imode3BB2R_ic.evec imove3BB2R_1.pdb 1 -m 1
```
In Ca case there are fewer springs than in full-atom. Thus, the amplitude was lowered (-a 0.4). In 3BB2R case, it is not necessary such modification since the number of springs is similar to full-atom.Its convenient to convert CG models to a full atom representation to avoid problems of compatibility with visualization software:
```
[Ca]   >  imove 1ab3.pdb imodeCA_ic.evec imoveCA_FULL_1.pdb 1 -m 0 -a 0.4 --model_out 2
[3BB2R]>  imove 1ab3.pdb imode3BB2R_ic.evec imove3BB2R_FULL_1.pdb 1 -m 1 --model_out 2
```
An extra output file named <b>&lt;basename&gt;_icf.evec</b> will contain the output modes of the corresponding CG level.</p>


### How to customize the potential energy model?

For a given structure and CG model, normal modes are determined by its potential energy, i.e. the spring network. In iMODE the potential energy can be customized in several ways 1) by distance-dependant functions 2) by topology and SS 3) by using custom potential.

#### Distance dependant functions

<table class="text" style="width: 670px;" border="2" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td width="220"><b>Functions</b></td>
<td width="80"><b>Options*</b></td>
<td width="300"><b>Description</b></td>
</tr>
<tr>
<td bgcolor="#f8f8f8" width="220">Inverse exponential (default)<br /><br />K = k/(1+(x/x0)^p), <br />if x &lt; c, else K=0</td>
<td bgcolor="#f9f9f9"><b>-P 0</b><br />--k0_c 10<br />--k0_k 1<br />--k0_x0 3.8<br />--k0_p 6</td>
<td bgcolor="#f9f9f9"><br />Distance cutoff (Å)<br />Scale factor<br />Inverse exponential center<br />Power term</td>
</tr>
<tr>
<td bgcolor="#f8f8f8">Simple distance cutoff<br /><br />K = k, <br />if x &lt; c, else K=0</td>
<td bgcolor="#f9f9f9"><b>-P 1</b><br />--k1_c 10<br />--k1_k 1</td>
<td bgcolor="#f9f9f9"><br />Distance cutoff (Å) <br />Scale factor</td>
</tr>
</tbody>
</table>
<p align="right"><i>*Bold options are mandatory.</i></p>
<p>For example, to use a Ca model with potential energy based on distance dependant functions, type:</p>
<div class="box-note">imode 1ab3.pdb -m 0 -P 0 -o imodeCA_IE <br />imode 1ab3.pdb -m 0 -P 1 -o imodeCA_C</div>
<p>The appearance of this potential energy models with default parameters is shown below. Springs are represented by red segments with thickness proportional to the force constant.</p>
<table class="text" style="width: 670px;" border="0" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td align="center"><b>Inverse exponential</b><br />(Stiffness inversely proportional to distance)</td>
<td align="center"><b>Simple distance cutoff</b><br />(Constant stiffness)</td>
</tr>
<tr>
<td><img style="border: 0;" title="Inverse exponential" src="assets/1ab3CAki_320.jpg" width="320" border="0" /></td>
<td><img style="border: 0;" title="Simple distance cutoff" src="assets/1ab3CAkc_320.jpg" width="320" border="0" /></td>
</tr>
</tbody>
</table>
<p>To customize the potential energy functions modify the default options; for example:</p>
<div class="box-note">imode 1ab3.pdb -m 0 -P 0 --k0_c 8 --k0_k 2 -k0_x0 2.5 -k0_p 4 -o imodeCA_IE2<br /> imode 1ab3.pdb -m 0 -P 1 --k1_c 5 --k1_k 2 -o imodeCA_C2</div>

#### Topology and Secondary Structure

iMODE permits customized inverse exponential functions according to both topology and SS. The basic command for topology and SS would be:</p>
```
>imode 1ab3.pdb -P 2 --func funcTSS.txt -o imodeTSS
```
The file (<a href="assets/funcTSS.txt">funcTSS.txt</a>) is mandatory with the following format:<br />(Note, "#"-beginning lines will be omitted)</p>
<pre># SS  n  k  x0 p
HH    0  2 3.8 6
HH    1  5 3.8 6
HH    2  3 3.8 6
HH   -1  2 3.8 6
EE    0  2 3.8 6
EE    1  5 3.8 6
EE    2  3 3.8 6
EE   -1  5 3.8 6
XX   -1  1 3.8 6
</pre>
Each line represents an inverse exponential function. The first column specifies the SS. For example, "HH" indicates that both atoms should belong to residues with a-helix SS. By default, SS identifiers are: "H" helix, "E" strand, and "C" coil; and any pair of them is allowed. The second column specifies the topology. Here topology represents the sequential distance between two residues; for example, if our protein sequence were ...A<span style="text-decoration: underline;">G</span>KT<span style="text-decoration: underline;">L</span>V..., the topology between underlined residues would be 3. The remaining columns define the inverse exponential functional parameters: k, x0 and p, (see the table above).
The wildcards for SS and topology are "XX" and "-1", respectively.
By default, the SS is computed internally, but any user-defined SS can be provided using the --ss option:
```
>imode 1ab3.pdb -P 2 --func funcTSS.txt --ss 1ab3.ss -o imodeTSSE
```
For example, you can use DSSP to compute SS (<a href="files/1ab3.dssp">1ab3.dssp</a>) and with the aid of <a href="files/dssp2ss.pl">this</a> simple Perl script you can convert it into our SS file format (<a href="files/1ab3.ss">1ab3.ss</a>)
```
>perl dssp2ss.pl 1ab3.dssp 1ab3.ss
```
Our SS file format (<a href="files/1ab3.ss">1ab3.ss</a>) is a simple two-column ASCII file. The first column corresponds to the sequence index, and the second to a single-character SS identifier.  

#### Customize potential energy by topology only

The basic command for topology is:  
```
>imode 1ab3.pdb -P 2 --func funcTOP.txt -o imodeTOP
```
<p>The topology functions file (<a href="assets/funcTOP.txt">funcTOP.txt</a>) is:</p>
<pre># SS  n  k  x0 p
XX    0  2 3.8 6
XX    1  9 3.8 6
XX    2  5 3.8 6
XX    3  3 3.8 6
XX    4  2 3.8 6
XX   -1  1 3.8 6
</pre>

#### Customize potential energy by SS only

The command to take into account SS is:
```
>imode 1ab3.pdb -P 2 --func funcHE.txt -o imodeHE
```
<p>The functions file (<a href="assets/funcHE.txt">funcHE.txt</a>) is:</p>
<pre># SS (j-i) k  x0 p
HH     -1  2 3.8 6
EE     -1  5 3.8 6
HE     -1  3 3.8 6
XX     -1  1 3.8 6
</pre>
<p>This file applies different functions to atom pairs belonging to residues with SS: H vs. H (HH), E vs. E (EE) and H vs. E (HE). The XX function will be applied to the remaining pairs of atoms.</p>
<Given the non-Helical or non-Sheet regions are more flexible than the rest, it could be handy to increase flexibility in those regions using: 
```
>imode 1ab3.pdb -P 2 --func funcCX.txt -o imodeCX
```
The functions file (<a href="assets/funcCX.txt">funcCX.txt</a>) is:</p>
<pre># SS (j-i)   k  x0 p
CC     -1  0.2 3.8 6
XX     -1    1 3.8 6
</pre>
<p>The springs associated with the last example are represented below. First and second function springs are colored in orange and red, respectively. For clarity, both kinds of springs were shown with similar thicknesses.</p>
<table class="text" style="width: 670px;" border="0" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td align="center"><img style="border: 0;" src="assets/1ab3CAkCCXX_320.jpg" width="320" border="0" /></td>
</tr>
</tbody>
</table>

#### User custom potential

The user can define its potential through a file using the -K option;
```
>imode 1ab3.pdb -K imodeKi_Kfile.dat -o imodeCP
```
<p>This ASCII file (<a href="media/files/imodeKi_Kfile.dat">imodeKi_Kfile.dat</a>) has three columns to define the force constants (K) for each atomic pair:</p>
<pre>1 2 9.962940E-01
1 3 9.292819E-01
1 4 6.086772E-01
1 5 9.329874E-01
1 6 8.701856E-01
...........
</pre>
Each line represents one spring. The first and second columns are the atomic indices (beginning with 1), and the third is the force constant
To obtain a Kfile template for your macromolecule that you can adapt to your convenience, use:
```
>imode 1ab3.pdb -P 1 --k1_c 10 --save_Kfile -o imodeKc
```
The resulting file, <b><a href="media/files/imodeKc_Kfile.dat">imodeKc_Kfile.dat</a></b>, will contain the force constants for the current potential energy model, in this case, the simple cutoff model.</p>

### Dealing with huge systems?

In iMOD, the maximum macromolecular size allowed to perform NMA is constrained by the amount of memory needed to diagonalize the Hessian matrix, and it depends on the employed architecture. For example, in a standard 32-bit linux box (the maximum memory addressed per program is about 2Gb), it can solve systems up to approximately 15000 degrees of freedom (DoF), i.e. about 7000-8000 amino acids in proteins or 3000 nucleotides in nucleic acids. On the other hand, 64-bit machines are only limited by available RAM. For example, NMA of a 50000 DoFs system would need a 64-bit computer with about 30Gb of RAM. Therefore a dimensionality reduction is mandatory when the system under study becomes huge for standard computers. To this end, we can fix some internal coordinates (ICs)  to reduce the degrees of freedom and fit the matrices into memory. There are three ways to accomplish this:
<ul>
<li>Fixing custom ICs.</li>
<li>Fixing by secondary structure</li>
<li>Fixing ICs randomly.</li>
</ul>
The simplest way to reduce the dimensionality is <b> fixing ICs randomly</b>some ratio of dihedral angles:
```
>imode 1aon.pdb -r 0.5 -o imodeR05
```
This will fix the 50% of available dihedral angles. Note the inter-chain rotational/translational degrees of freedom are always maintained mobile. To illustrate this reductionist approach we propose the following practical examples with a HUGE viral system:
<ul>
<li><a href="#FAQ_CCMV_NMA">NMA of the closed CCMV capsid</a></li>
<li><a href="#CCMV_morph">Morphing the closed CCMV capsid into the swollen form</a> (iMORPH)</li>
</ul>
<a name="FAQ_CCMV_NMA"></a>NMA of the closed CCMV capsid<hr />The capsid of the Cowpea Chlorotic Mottle Virus (CCMV) is a huge protein structure composed of 180 chains, 28620 amino acids and 214440 atoms. ICs mean about 58000 ICs: 56994 dihedral angles and 1074 inter-chain rotational/translational variables. Performing NMA with 58000 ICs is impractical in a standard PC box since a 64-bit computer with about 30Gb of RAM would be needed, and each diagonalization step would last even days. To overcome this we are going to fix the 90% of dihedral angles while keeping mobile all rotational/translational degrees of freedom:
<div class="box-note" style="text-align: justify;">imode <a href="media/files/1cwp_prot.pdb.gz">1cwp_prot.pdb</a> -o 1cwpDH09 -r 0.9 --save_fixfile</div>
<pre>imode&gt;
imode&gt; Welcome to the NMA in Internal Coordinates tool v1.10
imode&gt;
imode&gt; Reading PDB file: 1cwp_prot.pdb
molinf&gt; Protein   1 chain  1 A segment  1 residues: 149 atoms: 1122
molinf&gt;                    2 B segment  1 residues: 164 atoms: 1226
molinf&gt;                    3 C segment  1 residues: 164 atoms: 1226
molinf&gt; Protein   2 chain  1 A segment  1 residues: 149 atoms: 1122
...................................................................
molinf&gt; Protein  60 chain  1 A segment  1 residues: 149 atoms: 1122
molinf&gt;                    2 B segment  1 residues: 164 atoms: 1226
molinf&gt;                    3 C segment  1 residues: 164 atoms: 1226
molinf&gt; SUMMARY:
molinf&gt; Number of Molecules ... 60
molinf&gt; Number of Chain ....... 180
molinf&gt; Number of Segments .... 180
molinf&gt; Number of Groups ...... 28620
molinf&gt; Number of Atoms ....... 214440
molinf&gt;
imode&gt; Coarse-Graining model: Full-Atom (no coarse-graining)
imode&gt; Selected model residues: 28620
imode&gt; Selected model (pseudo)atoms: 214440
imode&gt; Number of Dihedral angles: 55920
imode&gt; Number of Inter-segment coords: 1074 (Rot+Trans)
imode&gt; Number of Internal Coordinates: 56994 (Hessian rank)
imode&gt; Input CG-model Fixed Internal Coordinates: 50328
imode&gt; Input CG-model Final Internal Coordinates (sizei) = 6666
imode&gt; Range of computed modes: 1-20
imode&gt; Creating pairwise interaction potential:
imode&gt; Inverse Exponential (16245240 nipas) cutoff= 10.0, k= 1.000000, x0= 3.8
imode&gt; Packed-Hessian/Kinetic matrices mem.= 177.769 Mb (rank= 6666)
imode&gt; Fast Hessian Matrix Building O(n^2) [hessianMFAx()] 17.24 sec
imode&gt; Fast Kinetic-Energy matrix Building O(n^2) [kineticMFAx()] 20.34 sec
imode&gt; Eigenvector matrix mem. = 1.067 Mb
imode&gt; Diagonalization with XSPGVX()... 380.06 sec
imode&gt; Showing the first 10 eigenvalues:
imode&gt;
imode&gt; MODE   EIGENVALUE
imode&gt;    1  1.72062e-04
imode&gt;    2  1.75517e-04
imode&gt;    3  1.77022e-04
imode&gt;    4  1.79158e-04
imode&gt;    5  1.81447e-04
imode&gt;    6  3.30420e-04
imode&gt;    7  3.39147e-04
imode&gt;    8  3.44462e-04
imode&gt;    9  3.57581e-04
imode&gt;   10  3.65270e-04
imode&gt;
imode&gt;
imode&gt; SAVED FILES:
imode&gt; Log file:                                                   1cwpDH09.log
imode&gt; Model PDB:                                            1cwpDH09_model.pdb
imode&gt; Fixation mask file:                                         1cwpDH09.fix
imode&gt; ICS eigenvectors:                                       1cwpDH09_ic.evec
imode&gt;
imode&gt; Bye!
</pre>
This way, only 6666 ICs were considered. Below you can check 5th and 18th normal modes, from the H and A and irreducible representations, respectively. On the left, the flash movies, on the left the displacement vectors.
<table border="0" cellspacing="0" cellpadding="0" align="center">
<tbody>
<tr>
<td>
<video   src="https://github.com/chaconlab/IMOD/assets/19269061/cea9efa2-bb02-41a5-84d0-8ceef242b930" autoplay="true" loop="true" controls="controls" >
<img src="https://github.com/chaconlab/IMOD/assets/19269061/cea9efa2-bb02-41a5-84d0-8ceef242b930" width="320">
</video>  
</td>
  <td><img src="assets/1cwpDH09_5_arrows_320.jpg" width="320" /></td>
</tr>
<tr>
<td>
  <video    src="https://github.com/chaconlab/IMOD/assets/19269061/89555403-0f26-428a-ac29-6795848888be" autoplay="true" width="320" loop="true" controls="controls" >
    <img src="https://github.com/chaconlab/IMOD/assets/19269061/89555403-0f26-428a-ac29-6795848888be"  width="320">
</video>  
</td>
<td><img src="assets/1cwpDH09_18_arrows_320.jpg" width="320" /></td>
</tr>
</tbody>
</table>
Morphing the closed CCMV capsid into the swollen form is covered in the <a href="#CCMV_morph">iMORPH tutorial</a>.

### How to fix ICs?

To reduce the dimensionality of the problem With iMOD you can fix in many ways the internal coordinate variables :
<ul>
<li>Randomly (commented before Q4) </li>
<li><a href="#FIX_X">Un-fix χ dihedral angle.</a></li>
<li><a href="#FIX_SS">By Secondary Structure.</a></li>
<li><a href="#FIX_IC">Customized  IC subset.</a></li>
</ul>

<a name="FIX_X"></a>
#### Un-fix any χ dihedral angle

<p>Our Internal Coordinates are φ, ψ, and χ dihedral angles for proteins and α, β, γ, ε, ζ, and χ for nucleic acids (see figure below). Another six additional rotational/translational degrees of freedom are added to every extra chain</p>
<table class="text" style="width: 480px;" border="0" cellspacing="4" cellpadding="2">
<tbody>
<tr>
<td align="center"><b>Protein</b></td>
<td align="center"><b>RNA</b></td>
</tr>
<tr>
<td width="320"><img style="border: 0;" title="Full-Atom" src="assets/Fullatom_modelR_320.jpg" width="240" border="0" /></td>
<td><img style="border: 0;" title="RNA" src="assets/RNA_model_320.jpg" width="240" border="0" /></td>
</tr>
</tbody>
</table>
<p>By default we consider all but χ. Removing these angles does not affect the low energy modes and will reduce the problem dimensionality by around 1/2 in proteins and 1/5 in nucleic acids.
```  
>imode 1ab3.pdb -x -o imodeX
```
  
<a name="FIX_SS"></a>
#### By secondary structure
  
<p>With iMOd you can fix the ICs depending on the secondary structure SS it belongs to. This can be done using the −−ss option followed by a letter identifier (H for helix, E for beta strands, and C for others). Note you may fix any combination of SS by adding an identifier as you need; for example, "−S EC" will fix beta and coil. To fix all ICs related to α-helices and β-sheets, just type prompt:
```
>imode 1ab3.pdb -S HE --save_fixfile -o imodeHE</div>
```
By default, the SS is computed internally, but any user can define it own SS through a file and using the −−ss option:
```
>imode 1ab3.pdb -P 2 --func funcTSS.txt --ss 1ab3.ss -o imodeTSSE
```
For example, you can use DSSP to compute SS (<a href="files/1ab3.dssp">1ab3.dssp</a>) and with the aid of <a href="files/dssp2ss.pl">this</a> simple Perl script you can convert it into our SS file format (<a href="files/1ab3.ss">1ab3.ss</a>)
```
>perl dssp2ss.pl 1ab3.dssp 1ab3.ss
```
Our SS file format (<a href="files/1ab3.ss">1ab3.ss</a>) is a simple two-column ASCII file. The first column corresponds to the sequence index and the second to a single-character SS identifier.  

<a name="FIX_IC"></a>
#### Fixing custom ICs by a mask</b></p>

Finally, you can fix any domain/s or region/s of your macromolecular structure using the −f option with a mask file as:
```
imode 1aon.pdb -f imodeFIX.fix -o imodeFIXED
```
where the mask file <b>imodeFIX.fix</b> is an ASCII file with four columns. The first column is the residue index (beginning with 0), and the rest represents the φ, ψ, and χ dihedral angles, respectively. In the nucleic acid case, the file will have seven columns instead of four,  to account for the (six) α, β, γ, ε, ζ, and χ dihedral angles.</p>
<p>A dummy mask (fully mobile) can be obtained using the −−save_fixfile option in iMODE program.
```  
>imode 1aon.pdb --save_fixfile -o imodeFIX</div>
```
such mask file looks like
<pre>0 0 0 1<br />1 1 0 1<br />.........<br />276 1 0 1<br />277 0 0 1<br />278 1 0 1<br />.........<br />522 1 0 1<br />523 0 0 1</pre>
To customize just change "1" by "0" for fixing ICs, save it, and use it with imode (−f option) to restrict the NMA only with the non-fixed ICs  variables.
<p>The extra zeros at some lines account for residues lacking corresponding ICs, i.e. Glycines and Alanines (no χ), and Prolines (no φ and χ). Note that the −x option must be added to keep mobile some χ dihedral angles. If the macromolecule had several chains, six inter-chain rotational/translational ICs are added: three x, y, and z translations and three rotations around x, y and z axis, respectively. For example, if there is a new chain after residue 187 (index 186) the mask file will be:</p>
<pre>.........<br />186 1 0 1<br />187 1<br />187 1<br />187 1<br />187 1<br />187 1<br />187 1<br />187 1 0 1<br />.........</pre>

### Be free to include protein, DNA, RNA and rigid ligands altogether



<table border="0" cellspacing="0" cellpadding="0" align="center">
<tbody>
<tr>
<td>
  <video    src="https://github.com/chaconlab/IMOD/assets/19269061/deadaa1f-735d-4c2e-8d75-00923251e6d7" autoplay="true" loop="true" controls="controls" >
</video>
</td>
<td>
  <video    src="https://github.com/chaconlab/IMOD/assets/19269061/c2cc8573-ebe0-471c-a439-5828be6d7060" autoplay="true" loop="true" controls="controls" >
</video>
</td>
<td>
  <video    src="https://github.com/chaconlab/IMOD/assets/19269061/10b9d54b-cefc-4b8a-894d-c91150f7d73e" autoplay="true" loop="true" controls="controls" >
</video></td>
</tr>




</tbody>
</table>


<a name="iMODFIT_tutorial"></a>
## iMODFIT and iMORPH

This tutorial is a practical guide for learning how to flexibly fit atomic models into low/medium resolution EM maps with IMODfit. We included some working examples with simple instructions and a benchmark setd. This tutorial is divided into three parts:</p>
<ul>
<li><a href="#Basic_fitting">Basic Flexible Fitting I. From open to close</a></li>
<li><a href="#Basic_fitting2">Basic Flexible Fitting II. From close to open</a></li>
<li><a href="#Bench52">The 52 proteins benchmark</a></li>
<li><a href="#CCMV_morph">Morphing a huge system with iMORPH: the CCMV capsid</a></li>
</ul>
<p> </p>

<a name="Basic_fitting"></a>
### Basic Flexible Fitting I. From open to close

First, download, uncompress, and untar the corresponding tutorial file. You will have all the necessary files to follow the tutorial. We recommend creating a new working directory, so all the output files will be stored on it.</p>
<p>To illustrate the basic procedure and the method performance, we are going to fit the high-resolution structure of GroEL monomer in an open state (1aon, cyan) into a 10Å resolution simulated EM <a href="media/files/1oel.ccp4.gz">closed map</a> (grey) obtained from the closed structure (1oel, yellow).</p>
<table border="0" cellspacing="2" cellpadding="0" align="center">
<tbody>
<tr>
<td><a href="assets/1aonTub_177.jpg"><img style="border: 0;" title="GroEL open (1aon) (Click to enlarge)" src="assets/1aonTub_177.jpg" width="177" height="232" border="0" /> </a></td>
<td align="center" width="200">F I T T I N G<br />(open −−&gt; closed)</td>
<td><a href="assets/1oelTubMapI_177.jpg"><img style="border: 0;" title="10Å resolution simulated EM map  										(from 1oel) (Click to enlarge)" src="assets/1oelTubMapI_177.jpg" width="177" border="0" /> </a></td>
</tr>
</tbody>
</table>
<p>To perform the fitting just type at the command prompt:</p>
<div class="box-note">imodfit 1aon.pdb 1oel.ccp4 10 0 -t</div>
<p>where 1aon.pdb is the initial structure, 1oel.ccp4 is the target map, 10 is the resolution in Angstroms, and 0 is the density cutoff to account for map densities. The −t option enables the output of the PDB movie with the fitting trajectory. Here is the screen output:</p>
<pre>imodfit&gt;
imodfit&gt; Welcome to iMODFIT v1.28
imodfit&gt;
imodfit&gt; Model PDB file: 1aon.pdb
molinf&gt; Protein   1 chain  1   segment  1 residues: 524 atoms: 3847
molinf&gt; SUMMARY:
molinf&gt; Number of Molecules ... 1
molinf&gt; Number of Chain ....... 1
molinf&gt; Number of Segments .... 1
molinf&gt; Number of Groups ...... 524
molinf&gt; Number of Atoms ....... 3847
molinf&gt;
imodfit&gt; Coarse-Graining model: Full-Atom (no coarse-graining)
imodfit&gt; Selected model number of residues: 524
imodfit&gt; Selected model number of (pseudo)atoms: 3847
imodfit&gt; Target Map file: 1oel.ccp4
imodfit&gt; Best filtration method: 2 FT(x10)=0.090s Kernel(x10)=0.080s
imodfit&gt; Number of Inter-segment coords: 0 (Rot+Trans)
imodfit&gt; Number of Internal Coordinates: 1033 (Hessian rank)
imodfit&gt; Range of used modes: 1-206 (19.9%)
imodfit&gt; Number of excited/selected modes: 4(nex)
imodfit&gt;
imodfit&gt;  Iter     score     Corr. NMA   NMA_time
imodfit&gt;     0  0.336409  0.663591   0   4.33 sec
imodfit&gt;   157  0.319447  0.680553   1   4.52 sec
.................................................
imodfit&gt;  4219  0.024751  0.975249  17   4.15 sec
imodfit&gt; 10000  0.017593  0.982407            END
imodfit&gt;
imodfit&gt; Movie file:                              imodfit_movie.pdb
imodfit&gt; Final Model:                            imodfit_fitted.pdb
imodfit&gt; Score file:                              imodfit_score.txt
imodfit&gt; Log file:                                      imodfit.log
imodfit&gt;
imodfit&gt; Success! Time elapsed  00h. 04' 04''
imodfit&gt; Bye!
</pre>
<p>The flexibly fitted structure is: <b>imodfit_fitted.pdb</b>.</p>
<p>iMODFIT also outputs the following files: </p>
<ul>
<li><i>imodfit_movie.pdb </i>--&gt; fitting trajectory</li>
<li><i>imodfit_score.txt </i>--&gt; score file to check for convergence</li>
<li><i>imodfit.log</i>--&gt; used command log</li>
</ul>
<p>Below some fitting trajectory snapshots (cyan) are represented simultaneously with the target structure (yellow). The final snapshot with the fitted structure is shown on the right.</p>
<table style="width: 400px;" border="0" cellspacing="2" cellpadding="0" align="center">
<tbody>
<tr>
<td><a href="assets/1aonTubMapFTub_initial_177.jpg"><img style="border: 0;" title="Initial Model (Click to enlarge)" src="assets/1aonTubMapFTub_initial_177.jpg" height="116" border="0" /></a></td>
<td><a href="assets/1aonTubMapFTub_05_177.jpg"><img style="border: 0;" title="Intermediate Model (Click to enlarge)" src="assets/1aonTubMapFTub_05_177.jpg" height="116" border="0" /></a></td>
<td><a href="assets/1aonTubMapFTub_18_177.jpg"><img style="border: 0;" title="Intermediate Model (Click to enlarge)" src="assets/1aonTubMapFTub_18_177.jpg" height="116" border="0" /></a></td>
<td><a href="assets/1aonTubMapFTub_31_177.jpg"><img style="border: 0;" title="Intermediate Model (Click to enlarge)" src="assets/1aonTubMapFTub_31_177.jpg" height="116" border="0" /></a></td>
<td><a href="assets/1aonTubMapFTub_40_177.jpg"><img style="border: 0;" title="Intermediate Model (Click to enlarge)" src="assets/1aonTubMapFTub_40_177.jpg" height="116" border="0" /></a></td>
<td><a href="assets/1aonTubMapFTub_final_177.jpg"><img style="border: 0;" title="Final Fitted Model (Click to enlarge)" src="assets/1aonTubMapFTub_final_177.jpg" height="116" border="0" /></a></td>
</tr>
</tbody>
</table>
<p>The fitting result is only 1.78Å Cα RMSD from the target structure, and the final correlation was high: 0.982. The quality of fitness and the excellent secondary structure maintenance can be appreciated in the flash movies below (front and rear views on the left and right, respectively). Note that no secondary structure constraint was used.</p>
<table border="0" cellspacing="0" cellpadding="0" align="center">
<tbody>
<tr>
    





<td>
    <video    src="https://github.com/chaconlab/IMODFIT/assets/19269061/2a4b52a1-03f8-4760-a9cd-ffe2b25a8bbd" autoplay="true" loop="true" controls="controls" >
</td>
<td>
      <video    src="https://github.com/chaconlab/IMODFIT/assets/19269061/1ef2c4dd-9401-4eb9-bb82-dafeffcda41f" autoplay="true" loop="true" controls="controls" >
</td>
</tr>
</tbody>
</table>
<p>For visualizing the results use your favorite program. To play the trajectory movie ( <i>imodfit_movie.pdb</i> ) we recomend <a href="http://www.ks.uiuc.edu/Research/vmd/">VMD</a>. The images and the movie were created using VMD with the POVray rendering engine.</p>
<p>Once you have run iMODFIT you should check for convergence. To this end just plot the score (i.e. 1−correlation) as a function of the iteration number using GNUplot with the <i>imodfit_score.txt</i> file:</p>
<pre>&gt; gnuplot -persist
&gt; gnuplot&gt; plot "imodfit_score.txt" u 1:2 w l
&gt; gnuplot&gt; exit
</pre>
<table border="0" cellspacing="2" cellpadding="0" align="center">
<tbody>
<tr>
<td><a href="assets/imodfit_score_320.jpg"><img style="border: 0;" title="Score profile  											(Click to Enlarge)" src="assets/imodfit_score_320.jpg" width="320" border="0" /></a></td>
</tr>
</tbody>
</table>
<p>Note(1): If the slope is not approximately horizontal at 5000−10000 you should run iMODFIT again to increase the number of maximum iterations (−i option). Alternatively, you can continue the fitting process introducing the final fitted structure as the initial model.</p>
<p>Note(2): The conformational refinement is a stochastic process; thus you should not expect to obtain the same screen output and the same results between different runs.</p>
<p> </p>

<a name="Basic_fitting2"></a>
### Basic Flexible Fitting II. From close to open

iMODFIT allows also the fitting from the closed structures as well. To perform this fitting use the following command:</p>
```
imodfit 1oel.pdb 1aon.ccp4 10 0 -t -o imodfit2
```
<p>Front and rear views of the fitting results are shown in the movies below. The initial closed structure, 1oel, is shown in cyan, the target open one, 1aon, in yellow, and its corresponding <a href="media/files/1aon.ccp4.gz">open map</a> in grey. The −o option is added to avoid overwriting previous results.</p>


<table style="width: 400px;" border="0" cellspacing="2" cellpadding="0" align="center">
<tbody>
<tr>
<td>
  <video    src="https://github.com/chaconlab/IMODFIT/assets/19269061/6c746ab5-5fdb-47c5-a7c6-896080becf3c" autoplay="true" loop="true" controls="controls" >
</video>  
</td>
<td>
  <video    src="https://github.com/chaconlab/IMODFIT/assets/19269061/c00816e5-9bf3-4ba4-b172-98a42d106ea1" autoplay="true" loop="true" controls="controls" >
</video>
</td>
</tr>
</tbody>
</table>
<The final structure is again very close to the target, i.e. 1.74Å Cα RMSD (corr.=0.985). As in the above case, the quality of fitness and the excellent Secondary Structure maintenance are evident. 
<p> </p>

<a name="Bench52"></a>
### The 52 proteins benchmark

<p>To test our methodology we build a benchmark formed by 52 simulated fitting problems, comprising a wide variety of macromolecular motions. To this end, we downloaded from the molecular motions database <a href="http://molmovdb.org/cgi-bin/browse.cgi">MolMovDB</a> 26 different protein pairs with displacements greater than 2Å Cα RMSD and sizes ranging from 100 to 1000 amino acids. Only those structures with less than 3% Ramachandran outliers (<a href="http://molprobity.biochem.duke.edu">Molprobity</a>) and without broken chains and missing atoms were admitted. The average displacement was 6.9Å with a standard deviation of 3.9Å. Note that each open/closed protein pair represents two different fitting problems, i.e. from open to closed and vice versa. It can be downloaded either from the iMODFIT "Install" page or directly from <a  href="https://chaconlab.org/downloads/Tools/iMODFIT/bench52.tar.gz">here</a>.</p>
<table class="text" border="0" cellspacing="0" cellpadding="6" align="center">
<tbody>
<tr>
<td>
<table class="text" border="0" cellspacing="0" cellpadding="3" align="center" bgcolor="#f5f5f5">
<tbody>
<tr>
<td><i>Open</i></td>
<td><i>Closed</i></td>
<td><i>Motion</i></td>
<td><i>Name</i></td>
<td> </td>
<td><i>#Residues</i></td>
<td><i>Cα RMSD (Å)</i></td>
</tr>
<tr>
<td><b>1l5e</b></td>
<td><b>1l5b</b></td>
<td><i>[D-h-2]</i></td>
<td>Cyanovirin-N</td>
<td> </td>
<td align="center">101</td>
<td align="center">8.85</td>
</tr>
<tr>
<td><b>1e7xA</b></td>
<td><b>1dzsB</b></td>
<td><i>[F-?-2]</i></td>
<td>Virus MS2 coat protein</td>
<td> </td>
<td align="center">129</td>
<td align="center">3.57</td>
</tr>
<tr>
<td><b>1cfd</b></td>
<td><b>1cfc</b></td>
<td><i>[D-h-2]</i></td>
<td>Calmodulin</td>
<td> </td>
<td align="center">148</td>
<td align="center">10.22</td>
</tr>
<tr>
<td><b>1cbuB</b></td>
<td><b>1c9kB</b></td>
<td><i>[F-s-2]</i></td>
<td>Adenosylcobinamide Kinase</td>
<td> </td>
<td align="center">180</td>
<td align="center">3.52</td>
</tr>
<tr>
<td><b>1ex6</b></td>
<td><b>1ex7</b></td>
<td><i>[D-h-2]</i></td>
<td>Guanylate Kinase (GDK)</td>
<td> </td>
<td align="center">186</td>
<td align="center">4.58</td>
</tr>
<tr>
<td><b>4ake</b></td>
<td><b>1ake</b></td>
<td><i>[D-h-2]</i></td>
<td>Adenylate Kinase (ADK)</td>
<td> </td>
<td align="center">214</td>
<td align="center">8.26</td>
</tr>
<tr>
<td><b>1gggA</b></td>
<td><b>1wdnA</b></td>
<td><i>[D-h-2]</i></td>
<td>Glutamine Binding Protein</td>
<td> </td>
<td align="center">220</td>
<td align="center">5.34</td>
</tr>
<tr>
<td><b>2lao</b></td>
<td><b>1lst</b></td>
<td><i>[D-h-2]</i></td>
<td>Lysine/Arginine/Ornithine (LAO) binding protein</td>
<td> </td>
<td align="center">238</td>
<td align="center">8.67</td>
</tr>
<tr>
<td><b>1urp</b></td>
<td><b>2dri</b></td>
<td><i>[D-h-2]</i></td>
<td>Ribose Binding Protein</td>
<td> </td>
<td align="center">271</td>
<td align="center">7.69</td>
</tr>
<tr>
<td><b>1ram</b></td>
<td><b>1leiA</b></td>
<td><i>[D-?-2]</i></td>
<td>NF-kappa B</td>
<td> </td>
<td align="center">273</td>
<td align="center">4.96</td>
</tr>
<tr>
<td><b>5at1</b></td>
<td><b>8atc</b></td>
<td><i>[S-a-2]</i></td>
<td>Aspartate Carbamoyltransferase</td>
<td> </td>
<td align="center">310</td>
<td align="center">2.41</td>
</tr>
<tr>
<td><b>1ckmA</b></td>
<td><b>1ckmB</b></td>
<td><i>[D-h-2]</i></td>
<td>mRNA capping enzyme</td>
<td> </td>
<td align="center">317</td>
<td align="center">4.35</td>
</tr>
<tr>
<td><b>3dap</b></td>
<td><b>1dap</b></td>
<td><i>[D-h-2]</i></td>
<td>Diaminopimelic Acid Dehydrogenase</td>
<td> </td>
<td align="center">320</td>
<td align="center">5.81</td>
</tr>
<tr>
<td><b>1bp5</b></td>
<td><b>1a8e</b></td>
<td><i>[D-h-2]</i></td>
<td>Transferrins (N-terminal lobe)</td>
<td> </td>
<td align="center">329</td>
<td align="center">12.16</td>
</tr>
<tr>
<td><b>1jqj</b></td>
<td><b>2pol</b></td>
<td><i>[D-s-2]</i></td>
<td>Beta DNA polymerase III</td>
<td> </td>
<td align="center">366</td>
<td align="center">2.81</td>
</tr>
<tr>
<td><b>1omp</b></td>
<td><b>1anf</b></td>
<td><i>[D-h-2]</i></td>
<td>Maltodextrin Binding Protein (MBP)</td>
<td> </td>
<td align="center">370</td>
<td align="center">7.23</td>
</tr>
<tr>
<td><b>8adh</b></td>
<td><b>6adh</b></td>
<td><i>[D-s-2]</i></td>
<td>Alcohol Dehydrogenase (ADH)</td>
<td> </td>
<td align="center">374</td>
<td align="center">2.43</td>
</tr>
<tr>
<td><b>9aat</b></td>
<td><b>1ama</b></td>
<td><i>[D-s-2]</i></td>
<td>Aspartate Amino Transferase (AAT)</td>
<td> </td>
<td align="center">401</td>
<td align="center">2.21</td>
</tr>
<tr>
<td><b>1bnc</b></td>
<td><b>1dv2</b></td>
<td><i>[D-h-2]</i></td>
<td>Biotin carboxylase</td>
<td> </td>
<td align="center">452</td>
<td align="center">5.38</td>
</tr>
<tr>
<td><b>1rkm</b></td>
<td><b>2rkm</b></td>
<td><i>[D-h-2]</i></td>
<td>Oligopeptide-binding protein</td>
<td> </td>
<td align="center">517</td>
<td align="center">5.77</td>
</tr>
<tr>
<td><b>1sx4</b></td>
<td><b>1oel</b></td>
<td><i>[C----]</i></td>
<td>GroEL</td>
<td> </td>
<td align="center">524</td>
<td align="center">15.83</td>
</tr>
<tr>
<td><b>1i7d</b></td>
<td><b>1d6m</b></td>
<td><i>[D-?-2]</i></td>
<td>DNA Topoisomerase III</td>
<td> </td>
<td align="center">620</td>
<td align="center">4.16</td>
</tr>
<tr>
<td><b>8ohm</b></td>
<td><b>1cu1</b></td>
<td><i>[D-h-2]</i></td>
<td>HCV Helicase</td>
<td> </td>
<td align="center">645</td>
<td align="center">6.06</td>
</tr>
<tr>
<td><b>1lfg</b></td>
<td><b>1lfh</b></td>
<td><i>[D-h-2]</i></td>
<td>Lactoferrin (LF)</td>
<td> </td>
<td align="center">691</td>
<td align="center">8.08</td>
</tr>
<tr>
<td><b>1ih7</b></td>
<td><b>1ig9</b></td>
<td><i>[C----]</i></td>
<td>Phage Rb69 DNA Polymerase</td>
<td> </td>
<td align="center">903</td>
<td align="center">7.16</td>
</tr>
<tr>
<td><b>1su4</b></td>
<td><b>1t5s</b></td>
<td><i>[C----]</i></td>
<td>Calcium ATPase pump</td>
<td> </td>
<td align="center">994</td>
<td align="center">17.99</td>
</tr>
</tbody>
</table>
</td>
</tr>
</tbody>
</table>
<p>MolMovDB's Motion Types:</p>
<ol style="list-style-type: lower-roman;">
<li>Motions of Fragments Smaller than Domains
<ul>
<li><em>[F-s-2] </em>--&gt; I.A. Motion is predominantly shear</li>
<li><i>[F-h-2] </i>--&gt; I.B. Motion is predominantly hinge</li>
<li><i>[F-?-2] </i>--&gt; I.C. Motion can not be fully classified at present</li>
<li><i>[F-n-2] </i>--&gt; I.D. Motion is not hinge or shear</li>
</ul>
</li>
<li>Domain Motions
<ul>
<li><i>[D-s-2] </i>--&gt; II.A. Motion is predominantly shear</li>
<li><i>[D-h-2] </i>--&gt; II.B. Motion is predominantly hinge</li>
<li><i>[D-?-2] </i>--&gt; II.C. Motion can not be fully classified at present</li>
<li><i>[D-n-2] </i>--&gt; II.D. Motion is not hinge or shear</li>
<li><i>[D-f-2] </i>--&gt; II.E. Motion involves partial refolding of tertiary structure</li>
</ul>
</li>
<li>Larger Movements than Domain Motions involving the Movement of Subunits
<ul>
<li><i>[S-a-2] </i>--&gt; III.A. Motion involves an allosteric transition</li>
<li><i>[S-n-2] </i>--&gt; III.B. Motion does not involves an allosteric transition</li>
<li><i>[C----] </i>--&gt; C----. Complex Protein Motions</li>
</ul>
</li>
</ol>

<a name="CCMV_morph"></a>
### Morphing a huge system with iMORPH: the CCMV capsid

The input structures are in `imorph_test/` (`1cwp_prot.pdb`, `ccmv_swln_1_full.vdb`).

<a name="FAQ_CCMV_MORPH"></a>Morphing the Closed CCMV capsid into the swollen form To illustrate iMORPH's performance on a huge system we are going to compute a feasible trajectory from the <a href="media/files/1cwp_prot.pdb.gz">closed</a> into the <a href="media/files/ccmv_swln_1_full.vdb.gz">swollen</a> structure. This "swelling", represents a huge concerted motion about 24.0 Å Ca RMSD where 2 nm-sized openings appear in the protein shell. Both structures were obtained from <a href="http://viperdb.scripps.edu/"> V IPERdb</a> and are shown below.
<table border="0" cellspacing="0" cellpadding="0" align="center">
<tbody>
<tr>
<td><img title="Closed CCMV" src="assets/ccmv_closed_320.jpg" width="320" /></td>
<td><img title="Swollen CCMV" src="assets/ccmv_open_320.jpg" width="320" /></td>
</tr>
</tbody>
</table>
As a consequence of both motion and system size we had to carry it out in two steps using some extra options: imorph 1cwp_prot.pdb ccmv_swln_1_full.vdb -i 200000 -r 1 -e 0.05 --morepdbs --nowrmsd -o ccmvmorph<br /> imorph ccmvmorph_fitted.pdb ccmv_swln_1_full.vdb -i 300000 -r 1 -n 0.99999 --morepdbs --prob plain -o ccmvmorph2 In first step we added: -e 0.05 to speed up convergence, --nowrmsd to disable the Weighted-RMSD alingment (which is not suited to huge motions), and --more_pdbs to force saving the fitted structure. Note this fitted structure was still about 5 Å Ca RMSD away from the target. In a second refinement step, we used all available modes (-n 0.99999) with a different mode selection scheme (--prob plain). Since we were closer to the target structure, the --nowrmsd option was removed. Note that to minimize NMA time in both steps only the rotational/translational ICs were considered (-r 1). Now a successful morphing <a href="media/files/ccmvmorph2_fitted.pdb.gz">result</a> is obtained. It's only 0.95 Å Ca RMSD from the target structure. You can check out its beautiful movie below.
<div style="text-align: center;">
    <video    src="https://github.com/chaconlab/IMOD/assets/19269061/6c8e167b-774d-4aae-aaa1-0fbfc377b4a9" autoplay="true" width="320" loop="true" controls="controls" >
</video>  

  
  </div>
  
