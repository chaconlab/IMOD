/*************************************************************************
 *                             iMOVE                                     *
 *************************************************************************
 * This program is part of iMOD: http://chaconlab.org/imod/index.html    *
 * (c) Jose Ramon Lopez-Blanco, Jose Ignacio Garzon and Pablo Chacon.    *
 * IQFR-CSIC's Structural Bioinformatics Group (2004-2011).              *
 *************************************************************************
 *                                                                       *
 *   It applies either ICS / CCS modes to a pdb model,                   *
 *   and outputs the deformed structures according to:                   *
 *   K-matrix, V/W-arrays, Simple rotation scheme, and linearly.         *
 *   (It takes into account Multiple-Chains and different CG-models)     *
 *                                                                       *
 *************************************************************************
 * This program is free software; you can redistribute it and/or modify  *
 * it under the terms of the GNU General Public License as published by  *
 * the Free Software Foundation; either version 2 of the License, or     *
 * (at your option) any later version.                                   *
 ************************************************************************/

#include <stdio.h> // needed in 48Gb-ubuntuserver

#include "libenergy/include/icosa.h"
#include <libxtc/include/trajectory.h> // Multi-PDB and .xtc trajectories
#include <cli/CmdLine.h>
#include "libnma/include/libnma_time.h" // Real-timer (Santi's)
#include "libnma/include/libnma_misc.h" // Mon's NMA related library
#include "libnma/include/libnma_io.h" // Mon's NMA Input-Output library
#include "libnma/include/libnma_cg.h" // Mon's NMA Coarse-Graining library
#include "libnma/include/libnma_move.h" // Mon's NMA IC-Motion library
#include "libnma/include/libnma_deriv.h" // Mon's NMA Derivatives library
#include "libenergy/include/pd2.h"
#include "libtools/include/Io.h"

// Boltzmann constant = 1.3806503 � 10-23 m2 kg s-2 K-1
// SimTK_MOLAR_GAS_CONSTANT_KCAL_ANGSTROM   1.9872065e-3L
// 	This is the gas constant R in (kcal/mol)/K.
// SimTK_BOLTZMANN_CONSTANT_KCAL_ANGSTROM   SimTK_MOLAR_GAS_CONSTANT_KCAL_ANGSTROM
// 	Boltzmann's constant in Kcal-Angstrom units of (kcal/mol)/kelvin; same as R.
#undef PI // a chaconlib header defines a shorter PI
#define PI 3.14159265358979323846
#define MAXLINE 200 // Maximum number of characters per readed line
double Kb = 0.00198717; // Kboltz (in Angstroms)

struct Amp {
	int i; // Normal mode index
	int s; // Number of samples
	double d; // Increment (delta) to obtain s samples, including maximum and minimum values = (max-min)/(s-1)
	double min; // Minimum amplitude
	double max; // Maximum amplitude
};

struct Mod {
	int i; // Normal mode index
	double q; // Normal mode coordinate
};

/*==============================================================================================*/
char version[]="1.02"; // version code
char name[FILE_NAME];
char file_pdb[FILE_NAME];
char file_ptraj[FILE_NAME];
char file_out[FILE_NAME];
bool xtc_switch = false; // =true --> save the samples as .xtc
xtc::MolTrajectory movie_file; // output samples
char fix_file[FILE_NAME];
char proj_file[FILE_NAME];
char dummy_string[FILE_NAME+64];
char k_file[FILE_NAME];
char file_loco[FILE_NAME]; // Input LOCO-ICOS file
char file_energy[FILE_NAME]; // Output Energies file
char amp[FILE_NAME]; // Amplitudes array
char pdb_ref[FILE_NAME]; // Reference PDB to compute RMSDs
char file_aln[FILE_NAME]; // Sequence alignment file name
float max_factor;
int type=0; // Chi/not-Chi dihedral angle
int model=2; // Coarse-Graining model
int mov_type; // Motion type
int typei = -1; // Internal coordinates type (output type of normal modes)
int modeli = -1; // Internal Coordinates model (output model of normal modes)
int ndiv,nev;
int nthreads = 1; // Number of threads used by move_vwMFA_par()
int fixmodel = 0; // =0 --> no ICs fixation
int initial = 0; // first frame index (from 0 to N-1)
int final = 99999999; // last frame
int aln_level = 1; // Clustal alignment level (1, 2 or 3 to match *, *: or *:. ,respectively)
double Ta; // Temperature
double amp_factor = 5; // Number of standard deviations to define maximum motion
double factor = 2; // Linear factor to control the motion amplitude easily
bool nomodel = false; // true = CG-model building and formating disabled (initial model)
bool saveformat_switch = false; // = true --> save formated input PDB
bool savemodel_switch = false; // = true --> save 3BB2R-model input PDB
bool fixFrag_switch = false;
bool fixIC_switch = false;
bool read_fixDH_switch = false;
bool verb = false;
bool nomass_switch = false;
bool defamp_switch = true; // by default, the RMSD thermal amplitude will be set.
bool lineal_switch = false; // = true, then lineal motion; otherwise "sinusoidal" bounce.
bool proj_switch = false; // Enables the generation if a PC-filtered MD-trajectory
bool harmonic_energy = false; // Enables harmonic energy calculation from a "Kfile"
bool loco_switch = true; // =true to enable LOCO-ICOS energy calculation
bool bump_switch = true; // =true to enable PD2-bump energy calculation
bool amp_switch = false;
bool ref_switch = false; // =true to compute RMSDs between samples and reference pdb
bool aln_switch = false; // =true --> Using only common atoms between initial and target atomic structures
bool nosave_pdb = false; // =true --> Disables PDB trajectory output
bool sim_switch = false; // =true --> Compute RMSD similitude matrix (all samples against all)

// *****************************************************
using namespace TCLAP;
void parseOptions(int argc, char** argv);

// Computes the harmonic energy of "mol" by using the provided force constants matrix "decint"
double molenergy(Macromolecule *mol,float *coord,twid *decint,int nipa);

// Exhaustive search routine for exhaustive sampling
//  amps --> Array of requested ranges
//  n --> Number of indices
//  is --> Array of indices (must be initialized to zeroes)
bool exhaustiver(Amp *amps, int n, int *is);

// *****************************************************
// *                        MAIN                       *
// *****************************************************
int main(int argc, char **argv)
{
	int num_res,num_atoms,index,iframe,iframe_old,i;
	Htimer ht_timer; // timer
	timerReal t1; // Santi's timer
	char prog[]="isearch"; // Program name

	printf("%s>\n%s> Welcome to the Internal Coordinates Conformational Search Tool v%s\n%s>\n",prog,prog,version,prog);

	// Parsing Input
	parseOptions(argc,argv);

	Amp *amps = NULL; // Mode amplitudes array
	int namps=0; // Number of mode amplitudes
	int nsamps=1; // Total number of samples
	FILE *f_energy = NULL;
	FILE *f_clust; // For clustering...
	Macromolecule **mols = NULL; // Array of macromolecules (all samples will be kept in memory)
	if( amp_switch )
	{
		int i=0,x=0;
		while(*(amp+i)) if (*(amp+i++) == '/') namps++; // Count "/" character occurrences...
		amps = (Amp *) malloc( sizeof(Amp) * (namps+1)); // Memory allocation
		i = 0;
		namps = 0;
		while(*(amp+i))
			if (*(amp+i++) == '/')
			{
				sscanf(amp+x,"%d,%d,%lf,%lf",&(amps[namps].i),&(amps[namps].s),&(amps[namps].min),&(amps[namps].max));
				amps[namps].d = (amps[namps].max - amps[namps].min) / (amps[namps].s-1);
				x=i; // Store '/' separator position
				namps++; // Count ";" character occurrences...
			}
		sscanf(amp+x,"%d,%d,%lf,%lf",&(amps[namps].i),&(amps[namps].s),&(amps[namps].min),&(amps[namps].max));
		amps[namps].d = (amps[namps].max - amps[namps].min) / (amps[namps].s-1);
		namps++; // Count ";" character occurrences...

		f_energy = fopen(file_energy,"w"); // Deleting old output file
		fprintf(f_energy,"# %6s %8s ","RMSDi","RMSDf");
		if(loco_switch)
			fprintf(f_energy,"%10s ","LOCO-ICOS");
		if(bump_switch)
			fprintf(f_energy,"%10s ","PD2-bump");

		fprintf(stderr,"%s> amp= %s   namps= %d\n",prog,amp,namps);
		fprintf(stderr,"%5s %9s %8s %8s %8s\n------------------------------------------\n","#mode","#samples","min","max","delta");
		for(i=0; i<namps; i++)
		{
			fprintf(stderr,"%5d %9d %8.3f %8.3f %8.3f\n",amps[i].i,amps[i].s,amps[i].min,amps[i].max,amps[i].d);
			fprintf(f_energy,"%9s%-3d","#  mode ",amps[i].i);
			nsamps *= amps[i].s; // multiply to obtain the total number of samples
		}

		fprintf(f_energy,"\n#---------------------------");
		for(i=0; i<namps; i++)
			fprintf(f_energy,"------------");
		fprintf(f_energy,"\n");
	}

	// LOCO-ICOS initialization stuff...
	double icosVertices[NVERT][3]; // Icosaedron vertices (size = 1.0)
	double ****loco = NULL; // Loco energy data: loco[NAAS][NAAS][NDIS][NTRI]
	if(loco_switch)
	{
		// Initialize icosahedron data
		init_icos(icosVertices); // Load an icosaedron of size = 1.0

		//	Allocate dynamic array of dimensions: loco[NAAS][NAAS][NDIS][NTRI]
		loco = (double ****) malloc( sizeof(double ***) * NAASloco );
		for(int i=0; i<NAASloco; i++)
		{
			loco[i] = (double ***) malloc( sizeof(double **) * NAASloco );
			for(int j=0; j<NAASloco; j++)
			{
				loco[i][j] = (double **) malloc( sizeof(double *) * NDIS );
				for(int k=0; k<NDIS; k++)
					loco[i][j][k] = (double *) malloc( sizeof(double) * NTRI );
			}
		}
		printf("%s> Reading LOCO-ICOS enegy file: %s\n",prog, file_loco);
		read_loco(loco, file_loco); // Load loco energy
	}

	// PD2 Bump filtering stuff
	Conditions *c5conds = NULL;
	Condition *c5cond;
	if(bump_switch)
	{
		c5conds= new Conditions();
		c5cond= new Condition(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1);
		// Selecting Backbone+CB
		c5cond->add(" N  ");
		c5cond->add(" CA ");
		c5cond->add(" C  ");
		c5cond->add(" O  ");
		c5cond->add(" CB ");
		c5conds->add(c5cond);
	}

	// CA  Conditions
	Condition *calpha = new Condition( -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 );
	calpha->add( " CA " );
	Conditions *calpha2 = new Conditions();
	calpha2->add( calpha );

	// NCAC  Conditions ( N-, CA-, C- selection)
	Condition *ncac = new Condition( -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 );
	ncac->add( " N  " );
	ncac->add( " CA " );
	ncac->add( " C  " );
	Conditions *ncac2 = new Conditions();
	ncac2->add( ncac );

	// Initialize aminoacids and nucleotids
	init_aminoacids();

	printf("%s> Input PDB-file %s\n",prog, file_pdb);
	movie_file.set(prog, file_out, xtc_switch, {file_pdb, file_ptraj});
	printf("%s> %s output file %s\n",prog, xtc_switch ? "XTC" : "Multi-PDB", movie_file.name());
	printf("%s> Number of frames to be generated %d\n",prog, ndiv);
	printf("%s> Normal Mode choosen %d\n",prog, nev);
	nev--; // NM indices range from 0 to nmodes-1

	// Reading input pdb
	printf( "%s> Reading PDB file %s\n",prog,file_pdb );
	Macromolecule * molr = new Macromolecule( "pdb" );
	molr->readPDB(file_pdb);
	molr->info(stdout);

	Macromolecule *refr = NULL; // Readed reference
	if(ref_switch)
	{
		// Reading reference pdb
		printf( "%s> Reading Reference PDB file %s\n",prog,pdb_ref);
		refr = new Macromolecule("pdb");
		refr->readPDB(pdb_ref);
		refr->info(stdout);
	}

	if(!nomodel)
	{
		// Formating PDB first
		printf( "%s> Formatting Input-PDB residues names\n",prog );
		molr->format_residues(false,model);
		if(saveformat_switch)
		{
			sprintf(dummy_string,"imove_format.pdb");
			molr->writePDB( dummy_string );
		}
		if(ref_switch)
		{
			printf( "%s> Formatting Reference-PDB residues names\n",prog );
			refr->format_residues(false,model);
		}
	}

	// Needed to match different CG-models
	// Warning: A "finer"-grained model is always expected as input!!!
	Macromolecule *molini;
	if(modeli != -1) // if an exchange in the CG-model is demanded
		molini = new Macromolecule(molr);

	Macromolecule *molx = NULL,*molNCACx = NULL;
	Macromolecule *refx = NULL;

	// Needed further to convert normal modes into the appropriate atomic model
	molini = new Macromolecule(molr); // Initial (readed and formatted) macromolecule copy

	// Setting Coarse-Graining model
	switch(model)
	{
	case 0: // CA-only + (NH and CO)-terminal model
		printf( "%s> Coarse-Graining model: CA-model\n",prog);

		// N,CA,C selection
		molNCACx = molr->select( ncac2 ); // Creates a new molecule selected from molr

		// Just-CA selection
		molx = molr->select_cpy( calpha2 ); // CA selection-copy
		if(ref_switch)
			refx = refr->select( calpha2 ); // Creates a new molecule selected from refr

		// Creates a CA-model with first NH and last CO pseudo-atoms of each segment.
		// Warning, atoms are not copied, they're just pointers to the original atoms.
		// setmass = true --> adds masses to Occupancy and Bfactor, otherwise not left unchanged.
		// nomass = true --> sets 1.0 masses to all CAs excepting NH and CO at segment endings
		//                   (unit mass is divided between NH or CO and their CAs)
		// nomass = false --> whole residue mass applied to all CAs excepting NH and CO at segment endings
		//                   ( 15, 28 and Residue_mass-(NH_mass or CO_mass) for NH, CO and its CAs)



		// Saving "NCAC" model
		if(savemodel_switch)
		{
			sprintf(dummy_string,"imove_ncacx.pdb");
			molNCACx->writePDB( dummy_string );
		}
		break;

	case 4: // CA-only
		printf( "%s> Coarse-Graining model: CA-only\n",prog);
		// if CA selection
		molx = molr->select( calpha2 );
		if(ref_switch)
			refx = refr->select( calpha2 );
		break;

	case 3: // N,CA,C-model
		printf( "%s> Coarse-Graining model: N,CA,C-model\n",prog);

		// N,CA,C selection
		molx = molr->select( ncac2 );
		if(!nomodel) // Sets masses (if it's needed)
			mass_NCAC( molx, nomass_switch );

		if(ref_switch)
		{
			// N,CA,C selection
			refx = refr->select( ncac2 );
			if(!nomodel) // Sets masses (if it's needed)
				mass_NCAC( refx, nomass_switch );
		}
		break;

	case 1: // 3BB2R model
		printf( "%s> Coarse-Graining model: 3BB2R\n",prog);
		molx = molr;
		if(!nomodel) // Makes 3BB2R model (if it's needed)
		{
			// CREATES a 3BB2R reduced model
			//     Each residue is represented by 3 backbone atoms and 2 side-chain atoms.
			//     Thus, 3 dihedral angles are needed for each residue (phi, psi, chi).
			//     There are a few exceptions: for Ala, Gly and Pro,
			//     and for the 1st and last residues.
			printf("%s> Creating 3BB2R reduced model:\n",prog);
			cg_3BBR2(molx);
		}
		if(ref_switch)
		{
			refx = refr;
			if(!nomodel) // Makes 3BB2R model (if it's needed)
			{
				printf("%s> Creating 3BB2R reduced model:\n",prog);
				cg_3BBR2(refx);
			}
		}
		break;

	case 2: // Full-Atom
		printf( "%s> Coarse-Graining model: Full-Atom (no coarse-graining)\n",prog);
		molx = molr;
		if(!nomodel) // Sets masses (if it's needed)
			mass_FA(molx, nomass_switch); // sets masses
		if(ref_switch)
		{
			refx = refr;
			if(!nomodel) // Sets masses (if it's needed)
				mass_FA(refx, nomass_switch); // sets masses
		}
		break;
	}

	// Saving current model
	if(savemodel_switch)
	{
		sprintf(dummy_string,"%s_model.pdb",prog);
		molx->writePDB( dummy_string, false ); // renumbers the PDB
	}

	bool *maskresmol,*maskresref,*maskmol = NULL,*maskref = NULL; // sequence alignment stuff (to deal with different sequence pdb reference)
	int nmatch,nalimol,naliref; // sequence alignment stuff (to deal with different sequence pdb reference)
	// Mon: Reading alignment mask file here?
	if(ref_switch && aln_switch)
	{
		printf( "%s> Reading Clustal's sequence alignment from: %s\n",prog,file_aln);
		read_aln(file_aln, &maskresmol, &nalimol, &maskresref, &naliref, &nmatch, aln_level);
		printf( "%s> %d residues matched!  nalimol= %d  naliref= %d\n",prog,nmatch,nalimol,naliref);

		maskmol = molx->maskres2maskatom(maskresmol);
		maskref = refx->maskres2maskatom(maskresref);


		// Counting number of non-hetero residues
		pdbIter *iter_seg;
		TMOL fragtype;
		Segment *seg;
		iter_seg = new pdbIter(molx, true, true, true, true );
		int nresmol = molx->get_num_fragments();
		for( iter_seg->pos_segment = 0; !iter_seg->gend_segment(); iter_seg->next_segment() )
		{
			seg = ( Segment * ) iter_seg->get_segment();
			fragtype = seg->getMolType();
			if(fragtype == tmol_smol) // if hetero
				nresmol--; // discount the number of not-hetero residues
		}
		iter_seg->clean_virtual();
		delete iter_seg;
		// Some checking...
		if(nalimol != nresmol)
		{
			printf("%s>\n%s> ERROR: Number of residues mismatch between Initial PDB (%d) and the corresponding sequence (%d) in: %s"
					"\n%s> Forcing exit!\n%s>\n",prog,prog,nresmol,nalimol,file_aln,prog,prog);
			exit(1);
		}

		// Counting number of non-hetero residues
		iter_seg = new pdbIter(refx, true, true, true, true );
		int nresref = refx->get_num_fragments();
		for( iter_seg->pos_segment = 0; !iter_seg->gend_segment(); iter_seg->next_segment() )
		{
			seg = ( Segment * ) iter_seg->get_segment();
			fragtype = seg->getMolType();
			if(fragtype == tmol_smol) // if hetero
				nresref--; // discount the number of not-hetero residues
		}
		iter_seg->clean_virtual();
		delete iter_seg;
		// Some checking...
		if(naliref != nresref)
		{
			printf("%s>\n%s> ERROR: Number of residues mismatch between Target PDB (%d) and the corresponding sequence (%d) in: %s"
					"\n%s> Forcing exit!\n%s>\n",prog,prog,nresref,naliref,file_aln,prog,prog);
			exit(1);
		}
	}

	float *coord=NULL;
	double energy=0.0; // will store computed energy
	twid *decint; // force constants matrix
	int nipa; // number of interacting pairs of atoms
	if(harmonic_energy)
	{
		printf ("%s> Getting coordinates single row (for molx)\n",prog);
		molx->coordMatrix( &coord );
		// Reading contacts form a force constants file (Klist)
		printf("%s> Reading force constants file for harmonic energy computations: %s",prog,k_file);

		// Read Force constants file (Kfile) allocating memory
		// Warning: if "coord" not provided, distances ".d" will not be updated!
		read_Kfile(&decint, &nipa, k_file, coord);
		printf(" (%d nipas readed) ",nipa);

		printf ("%s> Free coordinates single row\n",prog);
	}

	// LOCO-ICOS energy stuff...
	int *iseq=NULL; // mobile loop sequence in integer indices
	char *seq; // 1-letter code sequence of Environment (without mobile loop)
	int nseq = 0; // number of residues
	Macromolecule *locomol;
	float *lococoord=NULL;
	double locoe=0.0; // Loco-icos energy
	if(loco_switch)
	{
		// N,CA,C selection
		locomol = molr->select_cpy( ncac2 ); // Creates a new molecule copied & selected from molr
		// Get sequence and number of residues, including sequence in Loco format
		seq = locomol->get_sequence(); // 1-letter code sequence of Environment (without mobile loop)
		nseq = locomol->get_num_fragments(); // number of residues
		seq2iseq(seq,&iseq,nseq);
		printf ("%s> Getting coordinates single row (for locomol)\n",prog);
		locomol->coordMatrix( &lococoord );
		delete locomol;
		// The "loco" energy calculation stuff...
		printf("%s> Input structure LOCO-ICOS energy: %f\n",prog,loco_energy(lococoord, iseq, nseq, loco, icosVertices));
	}

	// P2D bump-energy stuff...
	Macromolecule *bumpmol;
	char *bumptype = NULL;
	int *bumpres = NULL;
	float *bumpcoord=NULL;
	int nbump = 0;
	double pd2e=0.0; // PD2 energy
	if(bump_switch)
	{
		if(model == 0 || model == 3)
			bumpmol = molini->select_cpy(ncac2); // N, CA, C selection
		else
			bumpmol = molini->select_cpy(c5conds); // N, CA, C, O, CB selection
		pd2_type(bumpmol, &bumptype); // Creates array of atomic types (N,CA,etc...) for the loop pocket
		nbump = bumpmol->get_num_atoms();
		pd2_res(bumpmol, &bumpres); // Creates array with the residue indices
		printf ("%s> Getting coordinates single row (for locomol)\n",prog);
		bumpmol->coordMatrix( &bumpcoord );
		delete bumpmol;
		// The "PD2" bump energy calculation stuff...
		printf("%s> Input structure PD2-bump energy: %f\n",prog,pd2_bump(bumpcoord, bumptype, bumpres, nbump));
	}

	// Reading ptraj
	double *eveci,*evali;
	int n_atoms,n_vects,ncompi;
	read_ptraj(file_ptraj,&eveci,&evali,&n_atoms,&n_vects,&ncompi);
	// Showing some "ptraj" info...
	printf("%s> Ptraj info: %s  vectors=%d  components=%d\n",prog,file_ptraj,n_vects,ncompi);

	// Deleting old output file
	if(!nosave_pdb)
		movie_file.create();

	// Some variables declarations
	int size;
	Atom *atom;
	pdbIter *iter_atoms;
	pdbIter *iter_seg;
	int i_atom;
	iter_seg = new pdbIter( molr, true, true, true, true ); // Iterator to screen segments

	// Initializing some internal coords. related residue properties
	// (# atoms, # units, # internal coordinates, etc...)
	tri *propsx;
	float matrix4[4][4];
	bool *addrotx=NULL; // Should be added ROTATIONs? (with fixing)
	int *unat; // needed

	switch(model)
	{
	case 0:
		properCA(molNCACx,&propsx,&unat);
		break;
	case 3:
		properCA(molx,&propsx,&unat);
		break;
	case 1:
	case 2:
		properMFA(molx,&propsx,&unat,type,model);
		break;
	}

	num_res = iter_seg->num_fragment();
	num_atoms = iter_seg->num_atom();
	printf( "%s> Selected model number of residues: %d\n",prog, num_res );

	// Counting number of dihedral and internal coordinates (number of degrees of freedom)
	if(mov_type == 3) // if Cartesian motion
	{
		size = molx->num_atoms() * 3;
	}
	else
	{
		// Theoretic number of DoFs= 3*T + 3*R -6 + Dihedral
		// (Before fixing, i.e. the fix-file format DoFs...)
		int old_size,seg_atoms=0;
		size = 0;
		old_size = size; // temp (Dihedral ICs)
		for( iter_seg->pos_fragment = 0; !iter_seg->gend_fragment(); iter_seg->next_fragment() ) // screen residues
			size += propsx[iter_seg->pos_fragment].nan; // Each residue may have different number of dihedral-angles!
		printf( "%s> Number of Dihedral angles: %d\n",prog, size );
		old_size = size;
		for( iter_seg->pos_segment = 0; !iter_seg->gend_segment(); iter_seg->next_segment() ) // screen segments
		{
			seg_atoms = (iter_seg->get_segment())->num_atoms();
			if(seg_atoms > 1)
				size += 6;
			else
				size += 3;
		}
		printf( "%s> Rotational/Translational ICs (Non-Eckart): %d\n",prog, size-old_size );
		size -= 6; // Eckart conditions
		printf( "%s> Predicted number of ICs (Eckart): %d\n",prog, size );
	}

	// Mobile Internal Coordinates selection variables
	bool *fixedx=NULL;
	int old_size;

	// Needed to match different CG-models
	// Warning: A "finer"-grained model is always expected as input pdb!!!
	Macromolecule *moli = NULL,*molNCAC;
	floating *evec;
	if(modeli != -1)
	{
		// Setting IC-Coarse-Graining model
		switch(modeli)
		{
		case 0: // CA-only + (NH and CO)-terminal model
			printf( "%s> Coarse-Graining model: CA-IC\n",prog);

			// N,CA,C selection
			molNCAC = molini->select( ncac2 );

			// Creates a CA-model with first NH and last CO pseudo-atoms of each segment.
			// Warning, atoms are not copied, they're just pointers to the original atoms.
			// setmass = true --> adds masses to Occupancy and Bfactor, otherwise not left unchanged.
			// nomass = true --> sets 1.0 masses to all CAs excepting NH and CO at segment endings
			//                   (unit mass is divided between NH or CO and their CAs)
			// nomass = false --> whole residue mass applied to all CAs excepting NH and CO at segment endings
			//                   ( 15, 28 and Residue_mass-(NH_mass or CO_mass) for NH, CO and its CAs)
			moli = cg_CA( molNCAC, true, nomass_switch ); // masses will be computed
			break;

		case 3: // N,CA,C-model
			printf( "%s> Coarse-Graining model: N,CA,C-model\n",prog);
			// N,CA,C selection
			moli = molini->select( ncac2 );
			mass_NCAC( moli, nomass_switch );
			break;
		case 1: // 3BB2R model
			printf( "%s> Coarse-Graining model: 3BB2R\n",prog);
			moli = new Macromolecule( molini );
			printf("%s> Creating 3BB2R reduced model:\n",prog);
			cg_3BBR2(moli);
			break;
		case 2: // Full-Atom
			printf( "%s> Coarse-Graining model: Full-Atom (no coarse-graining)\n",prog);
			moli = molini;
			mass_FA(moli); // sets masses
			break;
		}
		num_atoms = moli->get_num_atoms();
		printf( "%s> Selected model number of (pseudo)atoms: %d\n",prog, num_atoms );

		tri *propsi;
		switch(modeli)
		{
		case 0:
		case 3:
			properCA(moli,&propsi,&unat);
			break;
		case 1:
		case 2:
			properMFA(moli,&propsi,&unat,typei,modeli);
			break;
		}

		// Saving "i" model
		if(savemodel_switch)
		{
			sprintf(dummy_string,"imove_i.pdb");
			moli->writePDB( dummy_string );
		}

		// Computing Total number of degrees of freedom
		int sizei = 0;
		pdbIter *iteri = new pdbIter( moli ); // iter to screen fragments (residues)
		for( iteri->pos_fragment = 0; !iteri->gend_fragment(); iteri->next_fragment() ) // screen residues
		{
			i=iteri->pos_fragment; // shorter
			// hessian matrix rank
			sizei += propsi[i].nan; // Each residue may have different number of dihedral-angles!
			// indices of first pseudo-atoms of each residue
			if ( i != 0 )
				propsi[i].k1 = propsi[i - 1].k1 + propsi[i].nat;
		}
		printf( "%s> Number of dihedral angles: %d\n",prog, sizei );
		delete iteri;

		int n_seg=0;
		int old_size;
		old_size = sizei; // temp
		pdbIter *iter_seg = new pdbIter( moli ); // Iterator to screen segments
		n_seg = iter_seg->num_segment();
		n_seg--; // (n_seg-1)
		sizei += 6*n_seg; // (n_seg-1)*6 aditional degrees of freedom must be added
		delete(iter_seg);
		printf( "%s> Input CG-model Inter-segment coords: %d (Rot+Trans)\n",prog, sizei-old_size );
		printf( "%s> Input CG-model Internal Coordinates: %d (sizei)\n",prog, sizei );

		// FIXATION of VARIABLES
		// Mobile Internal Coordinates selection "i"-model
		// Fixation array is related to "i"-model, not to "current" one!
		// input: fixedi ---> output: fixedx
		bool *fixedi=NULL;
		if(fixmodel != 0)
		{
			if( !(fixedi = (bool *)malloc(sizeof(bool)*sizei) ) ) // Allocate memory
			{
				printf("Unable to allocate memory. Forcing exit!\n");
				exit(1);
			}
			old_size = sizei;
			switch(fixmodel)
			{
			case 2:
				sizei = read_fixIC(fix_file,moli,propsi,fixedi);
				break;
			case 3:
				sizei = read_fixDH(fix_file,moli,propsi,fixedi,typei,modeli);
				break;
			default:
				printf("Sorry, unknowk fixation method!\nForcing exit\n");
				exit(1);
				break;
			}
			printf("%s> Input CG-model Fixed Internal Coordinates: %d\n",prog, old_size-sizei );
			printf("%s> Input CG-model Final Internal Coordinates (sizei) = %d\n\n",prog,sizei);
		}

		// Creates two auxiliar arrays with segment properties (needed due to fixing):
		//   addrot[#seg] --> true, if 3 additional rotations should be added due to fixing.
		//   effseg[#seg] --> <int>, with the number of "effective segment" for #seg.
		// (Allocates memory itself, if it's needed)
		bool *addrot; // Should be added ROTATIONs? (with fixing)
		int *effseg; // Effective segment indices
		sizei = seg_props(moli, propsi, fixedi, modeli, typei, &addrot, &effseg);
		printf( "%s> Number of ICs predicted by seg_props(): %d\n",prog, sizei );

		// Some checking: Number of ptraj vector components must match internal coordinates found in PDB (size)
		if( ncompi != sizei )
		{
			printf("%s> Sorry!\n%s> Mismatch between input ptraj file (%d) and input coarse-graining model (%d).\n%s> Please, check input: pdb, ptraj or --type\n",prog,prog,ncompi,sizei,prog);
			exit(1);
		}

		if(fixedi != NULL)
		{
			if( !(fixedx = (bool *)malloc(sizeof(bool)*size) ) )
			{
				printf("Unable to allocate memory. Forcing exit!\n");
				exit(1);
			}

			// Change fix-arrays (internal coordinates) from a "i" model into a "f" model.
			// WARNING: "i" is ALLWAYS the finer-grained model, "f" is ALLWAYS the coarser-grained model.
			//          (no memory allocation is performed)
			// inverse = false (default): Matching "f" DoFs will be set to "i"'s ones (all "f" DoFs will be filled)
			// inverse = true: Matching "i" DoFs will be set to "f"'s ones, (not-matching "i" DoFs will be = zero)
			// "i"-model should be allways "finer" than "f"-model
			if(model > modeli) // x-model > i-model  -->  "inverse" ("x" filled with "i")
				changefixIC(molx, propsx, propsi, fixedx, fixedi, model, type, modeli, typei, true);
			else if (model == modeli) // current-model == i-model --> lets see...
			{
				if(type >= typei) // x-type >= i-type --> "inverse" ("x" filled with "i")
					changefixIC(molx, propsx, propsi, fixedx, fixedi, model, type, modeli, typei, true);
				else // x-type < i-type --> "normal" ("x" filled with "i")
					changefixIC(moli, propsi, propsx, fixedi, fixedx, modeli, typei, model, type, false);
			}
			else // x-model < i-model  --> "normal" ("x" filled with "i")
				changefixIC(moli, propsi, propsx, fixedi, fixedx, modeli, typei, model, type, false);

			// Counting new DoFs (for output model)
			old_size=0;
			for(i=0; i<size; i++)
				if(!fixedx[i]) // if "f" DoF is fixedx
					old_size++;
			printf( "%s> Output CG-model fixed coordinates: %d \n",prog, old_size );
			printf( "%s> Output CG-model previous mobile coordinates: %d \n",prog, size );
			size -= old_size;
			printf( "%s> Output CG-model mobile coordinates (size): %d \n",prog, size );
		}

		// "f" FLOATING precission eigenvectors
		printf("%s> Eigenvector matrix memory-size (floating)= %.3f Mb\n",prog,((float)sizeof(floating)*size*n_vects)/1e6);
		if( !( evec = (floating *) malloc(size*n_vects * sizeof(floating)) ) )
		{
			printf("Sorry, unable to allocate Eigenvectors memory!!! Try a lower \"nevec\".\nForcing exit!!!\n\n");
			exit(1);
		}
		// "eigvec" initialization
		for(i=0; i<size*n_vects; i++)
			evec[i]=0.0;

		// Converting Input IC-eigenvectors model/type into current one
		// Change normal modes (internal coordinates) from a "i" model into a "f" model.
		// WARNING: "i" is ALLWAYS the finer-grained model, "f" is ALLWAYS the coarser-grained model.
		// inverse = false (default): Matching "f" DoFs will be set to "i"'s ones (all "f" DoFs will be filled)
		// inverse = true: Matching "i" DoFs will be set to "f"'s ones, (not-matching "i" DoFs will be = zero)
		// "i"-model should be allways "finer" than "f"-model
		if(model > modeli) // "inverse" we want: current-model <-- i-model
			changemodelIC(molr, propsx, propsi, evec, eveci, fixedx, fixedi, n_vects, size, sizei, model, type, modeli, typei, true);
		else if (model == modeli) // i-model == f-model  --> normal
		{
			if(type >= typei) // "inverse" we want: current-model <-- i-model
				changemodelIC(molr, propsx, propsi, evec, eveci, fixedx, fixedi, n_vects, size, sizei, model, type, modeli, typei, true);
			else // "normal" we want: i-model --> current-models
				changemodelIC(moli, propsi, propsx, eveci, evec, fixedi, fixedx, n_vects, sizei, size, modeli, typei, model, type, false);
		}
		else // current-model < i-model -->  // "normal" we want: i-model --> current-models
			changemodelIC(moli, propsi, propsx, eveci, evec, fixedi, fixedx, n_vects, sizei, size, modeli, typei, model, type, false);
	}
	else
	{
		// Eigenvectors will be the readed ones
		evec = eveci;

		if(fixmodel != 0)
		{
			if( !(fixedx = (bool *)malloc(sizeof(bool)*size) ) ) // Allocate memory
			{
				printf("Unable to allocate memory. Forcing exit!\n");
				exit(1);
			}
			old_size = size;
			switch(fixmodel)
			{
			case 2:
				size = read_fixIC(fix_file,molx,propsx,fixedx);
				break;
			case 3:
				size = read_fixDH(fix_file,molx,propsx,fixedx,type,model);
				break;
			default:
				printf("Sorry, unknown fixation method!\nForcing exit\n");
				exit(1);
				break;
			}
			printf("%s> Number of Fixed Internal Coordinates: %d\n",prog,old_size-size );
			printf("%s> Final Internal Coordinates (size) = %d\n\n",prog,size);
		}

		// Creates two auxiliar arrays with segment properties (needed due to fixing):
		//   addrot[#seg] --> true, if 3 additional rotations should be added due to fixing.
		//   effseg[#seg] --> <int>, with the number of "effective segment" for #seg.
		// (Allocates memory itself, if it's needed)
		int *effsegx=NULL; // Effective segment indices
		if(mov_type != 3) // if not-cartesian motion
		{
			size = seg_props(molx, propsx, fixedx, model, type, &addrotx, &effsegx);
			printf( "%s> Number of ICs predicted by seg_props(): %d\n",prog, size );
			free(effsegx);
		}

		// Some checking: Number of ptraj vector components must match internal coordinates found in PDB (size)
		if( ncompi != size )
		{
			printf("%s> Sorry!\n"
					"%s> Mismatch between input ptraj file (%d) and input CG-model (%d).\n"
					"%s> Please, check input: pdb, ptraj or --type\n",prog,prog,ncompi,size,prog);
			exit(1);
		}
	}


	// Each move should have an amplitude related to its RMSD at temperature T;
	// the Go's paper about variance in DAS is:
	// Go, N. Biophys. Chem., 53 (1990) 105-112. "A theorem on amplitudes of
	// thermal atomic fluctuations in large molecules ... calculated by NMA".
	//
	// Given we move in DAS directly (without Jacobian), we need an expression for the
	// DAS normal mode coordinate "ti". Lets see ec.(25):
	// 		MSD = <ti^2> = Kb*T/Li   (where Li is the i-th eigenvalue)
	// 		RMSD(ti) = sqrt( Kb*T/L )
	//
	// Assuming Boltzmann distribution and thermal equilibrium we can determine the
	// population above (or below) any given energy at any temperature "T", lets do it:
	// Boltzmann distribution function is:
	// 		f(E) = exp( -E/KbT )/KbT   (normalized to a probability of 1)
	// Calculating its integral between E=0 and E=E' we get the fraction
	// of population below energy E' (Fb):
	// 		F(E) = -exp( -E/KbT )  ---->  Fb(E') = 1 - exp( -E'/KbT )
	// Thus, the fraction above E' (Fa) is:
	// 		Fa(E') = exp( -E'/KbT )
	// If E' = s*Kb*T , we have:
	// 		Fa(E'= s*Kb*T) = exp( -s )
	// In this case, we can compute the following table:
	//  s(amp_factor)     Fa(E')
	//  1                0.36788
	//  2                0.13534
	//  3                0.04979
	//  4                0.01832
	//  5                0.00673795 **
	//  6                0.00248752
	// 10                0.0000454
	// **By default, we choose s=5 to define the maximum feasible end to end motion.
	// (about 0.67% of the molecules would have this energy level)
	// Note that given the equipartition theorem, each system vibrational DoF
	// will have  <Evib> = KbT , kinetic-->KbT/2 and potential-->KbT/2
	//
	// THE MATH (21/9/2010):
	//	The potential energy associated to a normal mode "i" is:
	//
	//	  Vi = 0.5 * eval_i * Qi^2                                 (1)
	//
	//	where, "eval_i" is the i-th eigenvalue and "Qi" is the normal
	//	coordinate (just a scalar).	Note eval_i has force constant units.
	//
	//	The classical Equipartition theorem says that each system
	//	vibrational degree of freedom will have an average energy about:
	//
	//	  <E> = Kb * T                                             (2)
	//
	//	  where, Kb is the Boltzmann constant and T the absolute temperature.
	//	This way,  using eq.1 and 2, the maximum average amplitude (Qi_max)
	//	will be:
	//
	//	  Qi_max = (2*Kb*T/eval_i)^0.5                            (3)
	//
	//	  Given the solutions of the generalized eigenvalue problem yield
	//	harmonic solutions, we generate the movie by applying the simple
	//	harmonic motion to the normal mode coordinate of interest:
	//
	//	  Qi(k) = Qi_max * sin( (k*PI)/(n_fram-1) )               (4)
	//
	//	  where, Qi(k) is the normal mode coordinate amplitude for a given
	//	frame, k is the frame index (ranging from -(n_fram-1)/2 to
	//	+(n_fram-1)/2), PI is 3.14..., and n_fram is the total number of
	//	frames in the movie.
	//
	//	  With the normal mode amplitudes, we can compute the IC amplitudes
	//	to be applied to each IC (y_a):
	//	  y_a(k) =  Qi(k) * q_i                                   (5)
	//
	//	  where, q_i is the eigenvector (in IC space). Note the vector y_a(k)
	//	represents the IC coordiante amplitudes to be applied in each movie
	//	frame.
	//
	//	  Obtaining the Cartesian coordinates is straightforward. One just
	//	have to rotate/translate each IC component of the vector y_i in the
	//	initial structure.
	//
	// Computing increment:
	max_factor = factor * sqrt( amp_factor * Kb * Ta / evali[nev] ) ; // not needed to divide by 2 because: increment = max/(ndiv-1)
	printf("%s> Maximum internal coordinate amplitude: %f\n",prog, max_factor);
	double increment = max_factor/(ndiv-1);
	double increment_old = 0.0;
	double step = 0.0;

	Macromolecule *dummy; // dummy model pdb
	Macromolecule *dummyCA; // dummy model pdb
	double *uu,*uu2; // some eigenvectors
	trd *der = NULL; // forces memory allocation
	Tcoor pos;
	double ***V = NULL, ***W = NULL;
	int **body1 = NULL; // (num_atoms x 4) sized integer matrix to store body 1/2 boundary information
	int nframe = 0;
	int written_frames = 0;

	// SELECTING MOTION TYPE:
	//
	switch(mov_type)
	{
	case 3: // LINEAL MOTION
	{
		if(proj_switch) // ED-trajectory regeneration enabled...
		{
			FILE *f_proj;
			if( !(f_proj = fopen(proj_file, "r")) )
			{
				printf("Msg(imove): Unable open file to be read %s\nForcing exit!\n\n",proj_file);
				exit(1);
			}

			double *projs;
			if( !(projs = (double *) malloc( sizeof(double) * (nev+1) )) )
			{
				fprintf(stderr,"Error, memory allocation failed \nForcing exit!\n");
				exit(1);
			}

			double *vector;
			if( !(vector = (double *)malloc( sizeof(double) * size)) )
			{
				fprintf(stderr,"Unable to allocate vector memory...\nForcing exit!\n");
				exit(1);
			}

			char c;
			int ok = 1;
			while( ok > 0 ) //
			{
				// Jumps to the next line... (and skips first line)
				do
				  c = fgetc(f_proj);
				while (c != '\n');

				if( fscanf(f_proj,"%d",&nframe) == EOF ) // get frame index
					ok = 0;
				for(int i=0; i <= nev;i++)
					if( fscanf(f_proj,"%lf",projs+i) == EOF ) // get PC projection
						ok = 0;

				if( ((initial <= 0 && final <= 0) || (nframe >= initial && nframe <= final)) && ok > 0)
				{
					printf("\r");
					printf("%s> Projecting frame= %5d...",prog,nframe);

					// Reset Cartesian vector...
					for(int j=0; j<size; j++)
						vector[j] = 0.0;

					// Converting from PC to Cartesian..
					for(int i=0; i <= nev;i++)
						for(int j=0; j<size; j++)
							vector[j] += evec[i*size + j] * projs[i];

					// Moving in Cartesian coords. from input structure...
					dummy = new Macromolecule(molx); // dummy model pdb
					move_cart(dummy, vector, 1);
					movie_file.write(dummy,nframe);
					written_frames++; // counting written frames
					delete dummy; // needed to free memory
				}
			}
			printf("\n");
			fclose(f_proj);
		}
		else // Standard mode animation...
		{
			index = nev * size; // Eigenvector index

			double energy_old;
			for(int k = -ndiv/2; k <= ndiv/2; k++) // screen frames
			{
				energy_old = energy;
				// Moving (translating internal coordinates into Cartesian space)
				if(k!=0)
				{
					// Each frame is now generated from the first one! (minimizes error)
					dummy = new Macromolecule(molx); // dummy model pdb
					move_cart(dummy, evec+index, k*increment);
					if(harmonic_energy)
					{
						// Computes the harmonic energy of "mol" by using the provided force constants matrix "decint"
						energy = molenergy(dummy,coord,decint,nipa);
						printf("%s> Adding frame %5d to Multi-PDB E= %10.3lf E2= %10.3f Eh= %8.3lf\n",prog,k,energy,energy_old-energy,evali[nev]*pow(k*increment,2));
					}
					else
						printf("%s> Adding frame %5d to Multi-PDB\n",prog,k);
					movie_file.write(dummy,k);
					delete dummy; // needed to free memory
				}
				else
				{
					if(harmonic_energy)
					{
						// Computes the harmonic energy of "mol" by using the provided force constants matrix "decint"
						energy = molenergy(molx,coord,decint,nipa);
						printf("%s> Adding frame %5d to Multi-PDB E= %10.3lf E2= %10.3f Eh= %8.3lf <-- 1st model (%s)\n",prog,k,energy,energy_old-energy,evali[nev]*pow(k*increment,2),file_pdb);
					}
					else
						printf("%s> Adding frame %5d to Multi-PDB <-- 1st model (%s)\n",prog,k,file_pdb);
					// Each frame is now generated from the first one! (minimizes error)
					movie_file.write(molx,k);
				}
			}
			free(coord);
		}
		break;
	}

	case 0:
	{
		printf("%s> Moving with Jacobian (K-matrix) (iterative linear approach)\n",prog);
		fflush(stdout);

		Macromolecule **movie;
		movie = (Macromolecule **) malloc( sizeof(Macromolecule *) * ndiv); // frames array (Macromolecules)
		index = nev*size; // Eigenvector index

		// First, Centering Macromolecule
		// Computing the PDB's Center of Mass (CoM)
		double mtot,mta;
		double r[3];
		r[0] = r[1] = r[2] = 0.0f;
		mtot = 0.0;

		if(model == 0 || model == 3)
			iter_atoms = new pdbIter( molNCACx ); // current frame iterator (N,CA,C selection)
		else
			iter_atoms = new pdbIter( molx ); // current frame iterator

		for( iter_atoms->pos_atom = 0; !iter_atoms->gend_atom(); iter_atoms->next_atom() )  // screens all-atoms
		{
			atom = ( iter_atoms->get_atom() );
			mta = atom->getPdbocc(); // Load mass...
			mtot += mta;
			atom->getPosition(pos);
			/* Sum(mass*coord) before putting the CoM at 0 */
			r[0] += mta * pos[0];
			r[1] += mta * pos[1];
			r[2] += mta * pos[2];
		}
		r[0] /= mtot;
		r[1] /= mtot;
		r[2] /= mtot;
		printf( "Msg(imove): Mass %8.8f Center %8.8f %8.8f %8.8f (shifting it to 0,0,0)\n", mtot, r[0], r[1], r[2] );
		// shift CM of pdb_model to 0,0,0
		for( iter_atoms->pos_atom = 0; !iter_atoms->gend_atom(); iter_atoms->next_atom() )  // screens all-atoms
		{
			atom = ( iter_atoms->get_atom() );
			atom->getPosition(pos);
			pos[0] -= r[0];
			pos[1] -= r[1];
			pos[2] -= r[2];
			atom->setPosition(pos);
		}
		delete iter_atoms;

		// Backwards motion
		iframe_old = ndiv/2;
		if(model == 0 || model == 3)
			// N,CA,C selection
			movie[iframe_old] = new Macromolecule(molNCACx); // current frame pdb
		else
			movie[iframe_old] = new Macromolecule(molx); // current frame pdb

		if(!lineal_switch) // "sinusoidal" bounce
			increment = 0.0;

		float *steps = NULL;
		if(loco_switch || bump_switch)
			steps = (float *) malloc(sizeof(float) * ndiv);

		for(int k = -1; k >= -(ndiv-1)/2; k--) // screen "backwards" frames
		{								       // this minimizes error...
			if(!lineal_switch) // "sinusoidal" bounce
			{
				// Updating increment (sinusoidal motion)
				increment_old = increment;
				increment = 0.5 * sin( (k*PI)/(ndiv-1) ) * max_factor; // 0.5 factor needed in sinusoidal motion
				step = increment - increment_old;
			}
			else
				step = -increment;

			iframe = k+ndiv/2; // frame index
			movie[iframe] = new Macromolecule(movie[iframe_old]); // current frame pdb
			if(loco_switch || bump_switch)
				steps[iframe] = increment; // For LOCO energy calculations
			// (iframe_old is updated at the loop end)

			// Getting coordinates single row (pseudo-atom model)
			movie[iframe_old]->coordMatrix( &coord );

			ht_timer.restart(); // timer
			switch(model)
			{
			case 0:
			case 3:
				// (N,CA,C-model)
				printf("%s>  ?) Computing CA-only K-matrix with dydqMCA3x() time=",prog);
				dydqMCA3x(movie[iframe_old],coord, &der, size, fixedx);
				break;
			case 1:
			case 2:
				printf("%s>  ?) Computing Full-Atom/3BB2R K-matrix with dydqMFAx() time=",prog);
				dydqMFAx(movie[iframe_old],coord, propsx, &der, type, model, size, fixedx, addrotx);
				break;
			}
			printf("%s\n",ht_timer.print_time_sec());

			// MOVING
			iter_atoms = new pdbIter( movie[iframe] ); // current frame iterator
			for(iter_atoms->pos_atom=0; !iter_atoms->gend_atom(); iter_atoms->next_atom())
			{   // screen atoms
				i_atom = size * iter_atoms->pos_atom; // a bit shorter...
				atom = iter_atoms->get_atom();
				atom->getPosition(pos); // get position
				for(int l=0; l< size; l++) // screen Dihedrals
				{
					pos[0] += der[i_atom + l].x * evec[index + l] * step;
					pos[1] += der[i_atom + l].y * evec[index + l] * step;
					pos[2] += der[i_atom + l].z * evec[index + l] * step;
				}
				atom->setPosition(pos); // set new position
			}

			iframe_old = iframe;
			delete iter_atoms;
		}

		// Forward motion
		iframe_old = ndiv/2;

		if(!lineal_switch) // "sinusoidal" bounce
			increment = 0.0;
		for(int k = 1; k <= ndiv/2; k++) // screen "backwards" frames
		{								   // this minimizes error...
			if(!lineal_switch) // "sinusoidal" bounce
			{
				// Updating increment (sinusoidal motion)
				increment_old = increment;
				increment = 0.5 * sin( (k*PI)/(ndiv-1) ) * max_factor; // 0.5 factor needed in sinusoidal motion
				step = increment - increment_old;
			}
			else
				step = increment;

			iframe = k+ndiv/2; // frame index
			movie[iframe] = new Macromolecule(movie[iframe_old]); // current frame pdb
			if(loco_switch || bump_switch)
				steps[iframe] = increment; // For LOCO energy calculations

			// Getting coordinates single row (pseudo-atom model)
			movie[iframe_old]->coordMatrix( &coord );

			ht_timer.restart(); // timer
			switch(model)
			{
			case 0:
			case 3:
				// (N,CA,C-model)
				printf("%s>  ?) Computing CA-only K-matrix with dydqMCA3x() time=",prog);
				dydqMCA3x(movie[iframe_old],coord, &der, size, fixedx);
				break;
			case 1:
			case 2:
				printf("%s>  ?) Computing Full-Atom/3BB2R K-matrix with dydqMFAx() time=",prog);
				dydqMFAx(movie[iframe_old],coord, propsx, &der, type, model, size, fixedx, addrotx);
				break;
			}
			printf("%s\n",ht_timer.print_time_sec());

			// MOVING
			iter_atoms = new pdbIter( movie[iframe] ); // current frame iterator
			for(iter_atoms->pos_atom=0; !iter_atoms->gend_atom(); iter_atoms->next_atom())
			{ // screen atoms
				i_atom = size * iter_atoms->pos_atom; // a bit shorter...
				atom = iter_atoms->get_atom();
				atom->getPosition(pos); // get position
				for(int l=0; l< size; l++) // screen Dihedrals
				{
					pos[0] += der[i_atom + l].x * evec[index + l] * step;
					pos[1] += der[i_atom + l].y * evec[index + l] * step;
					pos[2] += der[i_atom + l].z * evec[index + l] * step;
				}
				atom->setPosition(pos); // set new position
			}

			iframe_old = iframe;
			delete iter_atoms;
		}

		// Saving Movie
		for(int k = 0; k < ndiv; k++) // screen frames
		{
			printf("%s> Adding frame %5d to Multi-PDB. ",prog,k);

			// ENERGY related stuff...
			if(loco_switch || bump_switch)
				fprintf(f_energy,"  %10f",steps[k]);
			if(loco_switch)
			{
				// N,CA,C selection
				locomol = movie[k]->select_cpy( ncac2 ); // Creates a new molecule copied & selected from molr
				locomol->coordMatrix( &lococoord );
				delete locomol;
				locoe = loco_energy(lococoord, iseq, nseq, loco, icosVertices);
				printf(" LOCO= %10f",locoe);
				fprintf(f_energy,"  %10.3f",locoe);
			}
			if(bump_switch)
			{
				bumpmol = movie[k]->select_cpy(c5conds); // N, CA, C, O, CB selection
				bumpmol->coordMatrix( &bumpcoord );
				delete bumpmol;
				// The "PD2" bump energy calculation stuff...
				pd2e = pd2_bump(bumpcoord, bumptype, bumpres, nbump);
				printf(" PD2= %10f",pd2e);
				fprintf(f_energy,"  %10.3f",pd2e);
			}
			if(loco_switch || bump_switch)
				fprintf(f_energy,"\n");

			// If CA-model
			if(model == 0)
			{
				dummy = movie[k];
				movie[k] = dummy->select_cpy( calpha2 ); // CA selection-copy
				delete dummy; // needed to free memory
			}

			// Placing back each frame into the original position
			iter_atoms = new pdbIter( movie[k] ); // current frame iterator
			for(iter_atoms->pos_atom=0; !iter_atoms->gend_atom(); iter_atoms->next_atom())
			{ // screen atoms
				atom = iter_atoms->get_atom();
				atom->getPosition(pos); // get position
				pos[0] += r[0];
				pos[1] += r[1];
				pos[2] += r[2];
				atom->setPosition(pos); // set new position
			}
			delete iter_atoms;

			// Saving multi-pdb
			movie_file.write(movie[k],k);
			delete movie[k];
			printf("\n");
		}
		break;
	}
	case 1: // Moving with V/W arrays
	{
		printf("%s> Moving with Jacobian computed \"in-situ\" from V/W-arrays (memory efficient)\n",prog);
		fflush(stdout);

		Macromolecule **movie;
		movie = (Macromolecule **) malloc( sizeof(Macromolecule *) * ndiv); // frames array (Macromolecules)
		index = nev*size; // Eigenvector index

		double mtot,mta;
		double r[3];
		r[0] = r[1] = r[2] = 0.0;
		mtot = 0.0;

		if(model == 0 || model == 3)
			iter_atoms = new pdbIter( molNCACx ); // current frame iterator (N,CA,C selection)
		else
			iter_atoms = new pdbIter( molx ); // current frame iterator

		// First, Centering Macromolecule
		// Computing the PDB's Center of Mass (CoM)
		for( iter_atoms->pos_atom = 0; !iter_atoms->gend_atom(); iter_atoms->next_atom() )  // screens all-atoms
		{
			atom = ( iter_atoms->get_atom() );
			mta = atom->getPdbocc(); // Load mass...
			mtot += mta;
			atom->getPosition(pos);
			/* Sum(mass*coord) before putting the CoM at 0 */
			r[0] += mta * pos[0];
			r[1] += mta * pos[1];
			r[2] += mta * pos[2];
		}
		r[0] /= mtot;
		r[1] /= mtot;
		r[2] /= mtot;
		printf( "%s> Mass %8.8f Center %8.8f %8.8f %8.8f (shifting it to 0,0,0)\n",prog, mtot, r[0], r[1], r[2] );
		// shift CM of pdb_model to 0,0,0
		for( iter_atoms->pos_atom = 0; !iter_atoms->gend_atom(); iter_atoms->next_atom() )  // screens all-atoms
		{
			atom = ( iter_atoms->get_atom() );
			atom->getPosition(pos);
			pos[0] -= r[0];
			pos[1] -= r[1];
			pos[2] -= r[2];
			atom->setPosition(pos);
		}
		delete iter_atoms;

		if(nthreads != 0) // NOT parallel
			printf("%s> Parallelization enabled, using: %d threads\n",prog,nthreads);
		else
			printf("%s> Parallelization disabled.\n",prog);

		// Backwards motion
		iframe_old = ndiv/2;
		if(model == 0 || model == 3)
		{
			// N,CA,C selection
			movie[iframe_old] = new Macromolecule(molNCACx); // current frame pdb
		}
		else
			movie[iframe_old] = new Macromolecule(molx); // current frame pdb

		if(!lineal_switch) // "sinusoidal" bounce
			increment = 0.0;

		for(int k = -1; k >= -ndiv/2; k--) // screen "backwards" frames
		{								   // this minimizes error...
			if(!lineal_switch) // "sinusoidal" bounce
			{
				// Updating increment (sinusoidal motion)
				increment_old = increment;
				increment = 0.5 * sin( (k*PI)/(ndiv-1) ) * max_factor; // 0.5 factor needed in sinusoidal motion
				step = increment - increment_old;
			}
			else
				step = -increment;

			iframe = k+ndiv/2; // frame index
			movie[iframe] = new Macromolecule(movie[iframe_old]); // current frame pdb

			// Getting coordinates single row (pseudo-atom model)
			movie[iframe_old]->coordMatrix( &coord );

			ht_timer.restart(); // timer
			switch(model)
			{
			case 0:
			case 3:
				printf("%s>  %2d Computing CA-only V/W-arrays with vwMCA3x() t=",prog,iframe);
				fflush(stdout);
				vwMCA3x(movie[iframe_old],coord,&V,&W,&body1,size,fixedx);
				break;
			case 1:
			case 2:
				printf("%s>  %2d Computing HA/C5 V/W-arrays with vwMFAx() t=",prog,iframe);
				fflush(stdout);
				vwMFAx(movie[iframe_old],coord,propsx,&V,&W,&body1,type,model,size,fixedx,addrotx);
				break;
			}
			printf("%s  mov=",ht_timer.print_time_sec());
			fflush(stdout);

			// MOVING
			ht_timer.restart(); // timer
			t1.startTimer();

			if(nthreads == 0) // NOT parallel
				move_VW(movie[iframe], step, evec, index, size, V, W, body1, model );
			else
				move_VWpar(movie[iframe], step, evec, index, size, V, W, body1, nthreads, model);

			printf("%s ",ht_timer.print_time_sec());
			t1.stopTimer();
			printf("(realtime= %lf s)\n",t1.getElapsedTime()); // Real elapsed time in seconds
			fflush(stdout);

			iframe_old = iframe;
		}

		// Forward motion
		if(!lineal_switch) // "sinusoidal" bounce
			increment = 0.0;

		iframe_old = ndiv/2;
		for(int k = 1; k <= ndiv/2; k++) // screen "backwards" frames
		{								   // this minimizes error...
			if(!lineal_switch) // "sinusoidal" bounce
			{
				// Updating increment (sinusoidal motion)
				increment_old = increment;
				increment = 0.5 * sin( (k*PI)/(ndiv-1) ) * max_factor; // 0.5 factor needed in sinusoidal motion
				step = increment - increment_old;
			}
			else
				step = increment;

			iframe = k+ndiv/2; // frame index
			movie[iframe] = new Macromolecule(movie[iframe_old]); // current frame pdb

			// Getting coordinates single row (pseudo-atom model)
			movie[iframe_old]->coordMatrix( &coord );

			ht_timer.restart(); // timer
			switch(model)
			{
			case 0:
			case 3:
				printf("%s>  %2d Computing CA-only V/W-arrays with vwMCA3x() t=",prog,iframe);
				fflush(stdout);
				vwMCA3x(movie[iframe_old],coord,&V,&W,&body1,size,fixedx);
				break;
			case 1:
			case 2:
				printf("%s>  %2d Computing HA/C5 V/W-arrays with vwMFAx() t=",prog,iframe);
				fflush(stdout);
				vwMFAx(movie[iframe_old],coord,propsx,&V,&W,&body1,type,model,size,fixedx,addrotx);
				break;
			}
			printf("%s  mov=",ht_timer.print_time_sec());
			fflush(stdout);

			// MOVING
			ht_timer.restart(); // timer
			t1.startTimer();

			if(nthreads == 0) // NOT parallel
				move_VW(movie[iframe], step, evec, index, size, V, W, body1, model );
			else
				move_VWpar(movie[iframe], step, evec, index, size, V, W, body1, nthreads, model);

			printf("%s ",ht_timer.print_time_sec());
			t1.stopTimer();
			printf("(realtime= %lf s)\n",t1.getElapsedTime()); // Real elapsed time in seconds
			fflush(stdout);

			iframe_old = iframe;
		}

		// Saving Movie
		for(int k = 0; k < ndiv; k++) // screen frames
		{
			// If CA-model
			if(model == 0)
			{
				dummy = movie[k];
				movie[k] = dummy->select_cpy( calpha2 ); // CA selection-copy
				delete dummy; // needed to free memory
			}

			// Placing back each frame into the original position (removing CoM centering)
			iter_atoms = new pdbIter( movie[k] ); // current frame iterator
			for(iter_atoms->pos_atom=0; !iter_atoms->gend_atom(); iter_atoms->next_atom())
			{ // screen atoms
				atom = iter_atoms->get_atom();
				atom->getPosition(pos); // get position
				pos[0] += r[0];
				pos[1] += r[1];
				pos[2] += r[2];
				atom->setPosition(pos); // set new position
			}
			delete iter_atoms;

			// Saving multi-pdb
			if(k!=ndiv/2)
				printf("%s> Added frame %5d to Multi-PDB\n",prog,k);
			else
				printf("%s> Added frame %5d to Multi-PDB <-- 1st model (%s)\n",prog,k,file_pdb);
			movie_file.write(movie[k],k);
			delete movie[k];
		}
		break;
	}
	case 2:
	{
		printf("%s> Moving analytically (moving internal coordinates by direct rotation)\n",prog);
		fflush(stdout);

		// Selected eigenvector memory allocation
		if( !(uu = (double *) malloc( sizeof(double) * size )) )
		{
			printf("%s> Memory allocation error!\n",prog);
			exit(1);
		}

		// Getting selected mode eigenvector components
		dihedral_comps(evec,nev,size,&uu);

		M4Rot *matrix4_op;
		for(int k = -ndiv/2; k <= ndiv/2; k++) // screen frames
		{
			// Moving (translating internal coordinates into Cartesian space)
			if(k!=0)
			{
				// "sinusoidal" motion
				if(!lineal_switch)
					step = 0.5 * sin( (k*PI)/(ndiv-1) ) * max_factor; // 0.5 factor needed in sinusoidal motion
				else
					step = k*increment;

				if(model == 3 || model == 0)
				{
					// Each frame is now generated from the first one! (minimizes error)
					dummy = new Macromolecule(molNCACx); // dummy model pdb
					move_dihedralMCAx(dummy,uu, propsx, step, type, model, fixedx);
					molNCACx->minRmsd(dummy,matrix4);
				}
				else
				{
					// Each frame is now generated from the first one! (minimizes error)
					dummy = new Macromolecule(molx); // dummy model pdb
					move_dihedralMFAx(dummy, uu, propsx, step, type, model, fixedx, addrotx);
					molx->minRmsd(dummy,matrix4);
				}

				// The protein is re-built from N-terminal every time we move it,
				// so we need to align it respecting the readed PDB model. (It's fast and works nice)
				matrix4_op = new M4Rot(matrix4);
				dummy->applyAtoms(matrix4_op);
				delete(matrix4_op);
			}
			else
			{
				if(model == 3 || model == 0)
					// Each frame is now generated from the first one! (minimizes error)
					dummy = new Macromolecule(molNCACx); // dummy model pdb
				else
					dummy = new Macromolecule(molx); // dummy model pdb
			}
			printf("%s> Added frame %5d to Multi-PDB.",prog,k);

			// If CA-model
			if(model == 0)
			{
				dummyCA = dummy->select_cpy( calpha2 ); // CA selection-copy
				movie_file.write(dummyCA,k);
				delete dummyCA;
			}
			else
				movie_file.write(dummy,k);

			// ENERGY related stuff...
			if(loco_switch || bump_switch)
				fprintf(f_energy,"  %10f",step);
			if(loco_switch)
			{
				// N,CA,C selection
				locomol = dummy->select_cpy( ncac2 ); // Creates a new molecule copied & selected from molr
				locomol->coordMatrix( &lococoord );
				delete locomol;
				locoe = loco_energy(lococoord, iseq, nseq, loco, icosVertices);
				printf(" LOCO= %10f",locoe);
				fprintf(f_energy,"  %10.3f",locoe);
			}
			if(bump_switch)
			{
				bumpmol = dummy->select_cpy(c5conds); // N, CA, C, O, CB selection
				bumpmol->coordMatrix( &bumpcoord );
				delete bumpmol;
				pd2e = pd2_bump(bumpcoord, bumptype, bumpres, nbump); // The "PD2" bump energy calculation stuff...
				printf(" PD2= %10f",pd2e);
				fprintf(f_energy,"  %10.3f",pd2e);
			}
			if(loco_switch || bump_switch)
				fprintf(f_energy,"\n");

			printf("\n");
			delete dummy; // needed to free memory
		}
		break;
	}

	// Exhaustive conformational sampling
	case 4:
	{
		// amp_switch
		printf("%s> Exhaustive sampling (moving internal coordinates by direct rotation)\n",prog);
		fflush(stdout);

		// Merged eigenvector memory allocation
		if( !(uu = (double *) malloc( sizeof(double) * size )) )
		{
			printf("%s> Memory allocation error!\n",prog);
			exit(1);
		}
		// Dummy eigenvector memory allocation
		if( !(uu2 = (double *) malloc( sizeof(double) * size )) )
		{
			printf("%s> Memory allocation error!\n",prog);
			exit(1);
		}

		M4Rot *matrix4_op;

		int *is; // indices-of-samples array (for exhaustive sampling)
		is = (int *) malloc( sizeof(int) * namps);
		for(int i=0; i<namps; i++)
			is[i] = 0; // initializing the indices-of-samples array

		// Exhaustive sampling loop
		double uua; // current mode amplitude
		float rmsd = 0.0,rmsdi; // Current and Initial RMSDs...
		int nsamples=0;
		fprintf(stderr,"%s> Total number of samples requested: %d\n",prog,nsamps);

		// Allocating memory for similitude matrix (for clustering)
		if(sim_switch)
			if(	!(mols = (Macromolecule **) malloc(sizeof(Macromolecule *) * nsamps)) )
			{
				fprintf(stderr,"Unable to allocate memory for all samples. Forcing exit!\n");
				exit(1);
			}

		do {
			// Debugging...

			// Merged mode generation
			for(int i=0; i<size; i++)
				uu[i] = 0.0; // Merged eigenvector initialization
			for(int n=0; n<namps; n++)
			{
				uua = amps[n].min + amps[n].d * is[n]; // current mode amplitude
				dihedral_comps(evec,amps[n].i-1,size,&uu2); // Getting eigenvector of selected mode
				for(int i=0; i<size; i++)
					uu[i] += uu2[i] * uua ; // Merging selected eigenvectors with the appropriate amplitude
			}

			// Moving (translating internal coordinates into Cartesian space)
			if(model == 3 || model == 0)
			{
				// Each frame is now generated from the first one! (minimizes error)
				dummy = new Macromolecule(molNCACx); // dummy model pdb
				move_dihedralMCAx(dummy,uu, propsx, 1.0, type, model, fixedx);
				molNCACx->minRmsd(dummy,matrix4);
			}
			else
			{
				// Each frame is now generated from the first one! (minimizes error)
				dummy = new Macromolecule(molx); // dummy model pdb
				move_dihedralMFAx(dummy, uu, propsx, 1.0, type, model, fixedx, addrotx);
				molx->minRmsd(dummy,matrix4);
			}

			// The protein is re-built from N-terminal every time we move it,
			// so we need to align it respecting the readed PDB model. (It's fast and works nice)
			matrix4_op = new M4Rot(matrix4);
			dummy->applyAtoms(matrix4_op);
			delete(matrix4_op);

			// If CA-model
			if(model == 0)
			{
				dummyCA = dummy->select_cpy( calpha2 ); // CA selection-copy

				// Compute RMSDs
				rmsdi = molx->minRmsd(dummyCA,matrix4); // RMSD between current sample and reference pdb
				if(ref_switch)
				{
					if(aln_switch)
						rmsd = refx->minRmsd(dummyCA,matrix4,maskref,maskmol);
					else
						rmsd = refx->minRmsd(dummyCA,matrix4); // RMSD between current sample and reference pdb
					// Apply rotation (not-necessary)
				}
				if(!nosave_pdb)
					movie_file.write(dummyCA,nsamples+1);

				if(sim_switch)
					mols[nsamples] = dummyCA;
				else
					delete dummyCA;
			}
			else
			{
				// Compute RMSDs
				rmsdi = molx->minRmsd(dummy,matrix4); // RMSD between current sample and reference pdb
				if(ref_switch)
				{
					if(aln_switch)
						rmsd = refx->minRmsd(dummy,matrix4,maskref,maskmol);
					else
						rmsd = refx->minRmsd(dummy,matrix4); // RMSD between current sample and reference pdb
					// Apply rotation (not-necessary)
				}
				if(!nosave_pdb)
					movie_file.write(dummy,nsamples+1);

				if(sim_switch)
					mols[nsamples] = dummy;
			}

			fprintf(stdout,"%s> Sample %5d: ",prog,nsamples+1);

			// Output RMSDs
			if(ref_switch)
			{
				fprintf(stdout,"%8.3f %8.3f ",rmsdi,rmsd);
				fprintf(f_energy,"%8.3f %8.3f ",rmsdi,rmsd);
			}

			// Output ENERGY related stuff...
			if(loco_switch || (bump_switch && (model == 3 || model == 0)) )
			{
				// N,CA,C selection
				locomol = dummy->select_cpy( ncac2 ); // Creates a new molecule copied & selected from molr
				locomol->coordMatrix( &lococoord );
				delete locomol;
			}

			if(loco_switch)
			{
//				// N,CA,C selection
				locoe = loco_energy(lococoord, iseq, nseq, loco, icosVertices);
				printf("LOCO= %10f ",locoe);
				fprintf(f_energy,"%10.3f ",locoe);
			}
			if(bump_switch)
			{
				if(model == 3 || model == 0)
				{
					pd2e = pd2_bump(lococoord, bumptype, bumpres, nbump); // The "PD2" bump energy calculation stuff...
				}
				else
				{
					bumpmol = dummy->select_cpy(c5conds); // N, CA, C, O, and CB selection
					bumpmol->coordMatrix( &bumpcoord );
					delete bumpmol;
					pd2e = pd2_bump(bumpcoord, bumptype, bumpres, nbump); // The "PD2" bump energy calculation stuff...
				}
				printf("PD2= %10f ",pd2e);
				fprintf(f_energy,"%10.3f ",pd2e);
			}

			// Output Normal mode coordinates
			for(int i=0; i<namps; i++)
			{
				fprintf(stdout,"%2d %8.2f ",is[i],amps[i].min + amps[i].d * is[i]); // Output current mode amplitudes (normal mode coordinates)
				fprintf(f_energy,"%2d %8.2f ",is[i],amps[i].min + amps[i].d * is[i]); // Output current mode amplitudes (normal mode coordinates)
			}

			if(loco_switch || bump_switch || ref_switch)
				fprintf(f_energy,"\n");

			printf("\n");
			if(!sim_switch)
				delete dummy; // needed to free memory

			nsamples++; // Counting number of samples sampled
		} while(exhaustiver(amps, namps, is));

		if(nsamples==nsamps)
			fprintf(stderr,"%s> Total number of samples sampled: %d\n",prog,nsamples);

		// Computing RMSDs between samples...
		if(sim_switch)
		{
			sprintf(dummy_string,"%s_sim.bin",name); //
			f_clust = fopen(dummy_string,"wb");
			fwrite(&nsamples,sizeof(int),1,f_clust); // Number of loops
			// Computing similarity matrix (RMSD)
			fprintf(stderr,"%s> Computing similarity matrix (RMSD).\n",prog);
			float simil;
			for(int i=0; i<nsamples; i++)
				for(int j=i+1; j<nsamples; j++)
				{
					simil = mols[i]->rmsd(mols[j]); // Compute RMSD(i,j)
					fwrite(&simil,sizeof(float),1,f_clust); // Similarity
				}
			fclose(f_clust);
			fprintf(stderr,"%s> Written similarity RMSD file: %s\n",prog,dummy_string);
		}
		else
		{
			fprintf(stderr,"%s> Error! Less samples sampled (%d) than requested (%d). Forcing exit!\n",prog,nsamples,nsamps);
			exit(1);
		}

		break;
	}

	}

	if(!movie_file.close())
		exit(1);
	if(proj_switch)
		printf("%s>\n%s> Success!\n%s> Written movie: %s (%d frames)\n",prog,prog,prog,movie_file.name(),written_frames);
	else
		printf("%s>\n%s> Success!\n%s> Written movie: %s (%d frames)\n",prog,prog,prog,movie_file.name(),ndiv);

	// Close energy file
	if(loco_switch || harmonic_energy)
	{
		fclose(f_energy);
		printf("%s> Written energies: %s\n",prog,file_energy);
	}

	printf("%s> Bye!\n",prog);
}

/*==============================================================================================*/
void parseOptions(int argc, char** argv)
{
	std::string temp;
	chacon::CmdLine cmd("isearch","Internal coordinates Conformational Search tool.", version );

	try {
		// Labeled arguments definition

        // DEVELOPER INPUT
		SwitchArg Sim("", "sim","Computes similitude matrix (RMSD between all samples pairs) into the file \"<basename>_sim.bin\" (default=disabled).", false);
		cmd.add( Sim );

		ValueArg<int> AlnLevel("","aln_level", "Clustal alignment level (1, 2 or 3 to match *, *: or *:. ,respectively) (default=1)",false,1,"int");
		cmd.add( AlnLevel );
	    ValueArg<std::string> AlnFile("","aln_file", "Clustal's \".aln\" file defining alignment between initial and target atomic structures.\n",false,"alnstring","string");
	    cmd.add( AlnFile );

        ValueArg<std::string> PdbRef("","pdb_ref", "Reference PDB to compute RMDS with each sample (default=disabled).",false,"energy-file","string");
        cmd.add( PdbRef );

		ValueArg<std::string> Loco("","loco", "Introducing a LOCO-ICOS energy data file (loco.score) enables LOCO-ICOS energy calculations.",false,"loco","string");
		cmd.add( Loco );
        ValueArg<std::string> HarmonicEnergy("","harmonic", "Enables harmonic energy calculations from the provided force constants file (Kfile) (DEVELOPER's).",false,"fixstring","string");
        cmd.add( HarmonicEnergy );
		SwitchArg NoSavePDB("","nosave_pdb", "Disables saving Multi-PDB file output: <basename>_samples.pdb", true);
		cmd.add( NoSavePDB );
		SwitchArg Xtc("","xtc", "Saves the trajectory as a GROMACS .xtc file plus a one-model PDB with the atom names (<name>_top.pdb) instead of a Multi-PDB (default=disabled).", false);
		cmd.add( Xtc );
		SwitchArg Energy("","energy", "Enable energy calculations and dump them into the text file <basename>_energy.e", true);
		cmd.add( Energy );
        ValueArg<std::string> FixIC("","fixIC", "Plain-text file defining the fixed Internal Coordinates. "
	    		"Each line will contain the index (0,1,...) of the ICs to be removed "
	    		"(DEVELOPER's).",false,"fixstring","string");
        cmd.add( FixIC );
		SwitchArg ChiOut("","chi_out", "Considers first CHI dihedral angle in output models (default=disabled) (DEVELOPER's).", true);
		cmd.add( ChiOut );
        // END DEVELOPER INPUT

		SwitchArg NoModel("", "nomodel","Disables PDB model building. "
				"Warning: introduced PDB model must match the CG selected with the -m option (default=disabled).", false);
		cmd.add( NoModel );

        ValueArg<int> NThreads("","nthreads", "Number of threads for parallel processing (only used if --mov 1)",false,1,"int");
		cmd.add( NThreads );

		ValueArg<int> FrameF("","final", "Final frame index as defined in proj file (default= last) (only active if --proj option is enabled)",false,99999999,"int");
		cmd.add( FrameF );
		ValueArg<int> FrameI("","initial", "Initial frame index as defined in proj file (default= first)",false,0,"int");
		cmd.add( FrameI );

        ValueArg<std::string> Proj("p","proj", "ED-trajectory projection file for filtration. The projection file with the components for each frame should be provided here.",false,"proj-file","string");
        cmd.add( Proj );

		ValueArg<int> MovType("","mov", "Motion Type (default=2): "
				"0=K-matrix, 1=V/W-arrays, 2=Simple-Rotations, 3=Linear (if Cartesian modes).",false,2,"int");
		cmd.add( MovType );
		SwitchArg LinealMotion("","linear", "Enables linear motion instead of sinusoidal bounce (default=disabled).", true);
		cmd.add( LinealMotion );
        ValueArg<int> ModelOut("","model_out", "Output Coarse-Graining model: 0=CA, 1=C5, 2=Heavy-Atom. "
        		"The default output model will be that selected with the -m option.",false,-1,"int");
        cmd.add( ModelOut );
		SwitchArg Cart("","cart", "Mandatory if Cartesian modes are supplied, otherwise moving in Internal Coordinates (default=disabled).", true);
		cmd.add( Cart );

	    ValueArg<std::string> FixFile("f","fixFile", "Input ASCII file defining the ICs that were fixed during NMA (default=disabled). "
	    		"If modes were computed removing arbitrary ICs, the user must introduce here the file generated by iMode's --save_fixfile option.",false,"fixstring","string");
        cmd.add( FixFile );

		ValueArg<double> Temp("T","temperature", "Temperature [K] (default=300).",false,300,"double");
		cmd.add( Temp );

		ValueArg<std::string> Amps("","amps", "Mode amplitudes. Format example, type \"1,10,-5,7/3,5,-2,4;\" to take ten samples of the first mode from -5 to 7 and five samples of the third mode from 2 to 4. (Introduce a single value for single amplitude).",false,"amps","string");
		cmd.add( Amps );

		ValueArg<int> Fram("c","frames", "Number of conformations generated (default=11). It should be an odd number!",false,11,"int");
		cmd.add( Fram );
		SwitchArg Chi("x","chi", "Considers first CHI dihedral angle (default=disabled).", true);
		cmd.add( Chi );
		ValueArg<int> Model("m","model", "Input modes Coarse-Graining model: 0=CA, 1=C5, 2=Heavy-Atom, 3=NCAC, 4=CA-only (default=2).",false,2,"int");
        cmd.add( Model );
        ValueArg<std::string> Name("o","name", "Output files basename (default=isearch).",false,"isearch","string");
        cmd.add( Name );

		// Defining required arguments (not labeled)
		UnlabeledValueArg<std::string> Pdb("pdb1","PDB input file.", true, "default","in_pdb");
		cmd.add( Pdb );
		UnlabeledValueArg<std::string> Ptraj("ptraj1","Normal modes input file (.evec).", true, "default","ptraj");
		cmd.add( Ptraj );

		// Parsing the command line.
		cmd.parse(argc,argv);

		// Getting the command line arguments.
		strcpy(name,((temp=Name.getValue()).c_str())); // Gets Basename
		strcpy(file_pdb,((temp=Pdb.getValue()).c_str())); // Gets PDB file name
		strcpy(file_ptraj,((temp=Ptraj.getValue()).c_str())); // Gets PDB file name
		sprintf(file_out,"%s_samples.pdb",name); // Samples PDB file
		xtc_switch = Xtc.isSet();
		sprintf(file_energy,"%s_samples.e",name); // Samples Energies and Amplitudes file

		strcpy(file_loco,((temp=Loco.getValue()).c_str()));


		Ta = Temp.getValue();
		ndiv = Fram.getValue();

		sim_switch = Sim.isSet();

    	nomodel = NoModel.isSet();

		nosave_pdb = NoSavePDB.isSet();

	    if(Model.isSet())
		{
			// "normal" run (Input model/chi equal to output)
			if( !ModelOut.isSet() && !ChiOut.isSet() ) // (no ModelOut and no ChiOut)
			{
				model = Model.getValue();
				modeli = -1; // forces "normal" run
				if(Chi.isSet())
					type = 2;
				else
					type = 0;
			}
			// if input model/chi different from output
			if( ModelOut.isSet() || ChiOut.isSet() )
			{
				modeli = Model.getValue();
				if(Chi.isSet())
					typei = 2;
				else
					typei = 0;
				model = ModelOut.getValue();
				if(ChiOut.isSet())
					type = 2;
				else
					type = 0;
			}
			if(model == 4) // if CA-only, then cartesian motion...
			{
				nomodel = true; // disabling formatting (reduces dirty warning messages when CA-only model...)
				mov_type = 3;

			}
		}
		else
			model = 2;

		if(Chi.isSet())
			type = 2;
		else
			type = 0;

		if(MovType.isSet())
			mov_type = MovType.getValue();
		else
			if(Cart.isSet())
				mov_type = 3; // lineal motion
			else
				mov_type = 2; // simple rotations motion

		lineal_switch = LinealMotion.isSet();

		if(AlnFile.isSet())
		{
			strcpy(file_aln,((temp=AlnFile.getValue()).c_str())); // Gets Alignment file name
			aln_switch = true;
			printf("Parser input: Alignment file (%s) for correspondence between initial and target models ENABLED!\n",file_aln);
		}
		aln_level = AlnLevel.getValue();
		printf("Parser input: Clustal alignment level: --aln_level = %d\n",aln_level);

		if(Amps.isSet())
		{
			strcpy(amp,((temp=Amps.getValue()).c_str()));
			if(strchr(amp,',') == NULL) // ',' not found...
				factor = atof(amp); // get single factor
			else // found
			{
				amp_switch = true;
				mov_type = 4;
			}
		}

        if(Proj.isSet())
    	{
    		strcpy(proj_file,((temp=Proj.getValue()).c_str())); // Gets ED-Trajectory-Projection-file
    		proj_switch = true;
    	}

		if(FrameI.isSet())
		{
			initial = FrameI.getValue();
			printf("pcatool> Parser: Initial frame= %d\n",initial);
		}
		if(FrameF.isSet())
		{
			final = FrameF.getValue();
			printf("pcatool> Parser: Final frame= %d\n",final);
		}

        if(FixIC.isSet())
    	{
    		strcpy(fix_file,((temp=FixIC.getValue()).c_str())); // Gets Fix-file
    		fixmodel = 2;
    	}

        if(HarmonicEnergy.isSet())
    	{
    		strcpy(k_file,((temp=HarmonicEnergy.getValue()).c_str())); // Gets Fix-file
    		harmonic_energy = true;
    	}

        if(FixFile.isSet())
    	{
    		strcpy(fix_file,((temp=FixFile.getValue()).c_str())); // Gets Fix-file
    		fixmodel = 3;
    	}

        if(PdbRef.isSet())
    	{
    		strcpy(pdb_ref,((temp=PdbRef.getValue()).c_str())); // Gets Fix-file
    		ref_switch = true;
    	}


		if(ndiv%2 == 0) // checking input
		{
			printf("Parser> Sorry, \"--frames\" should be an odd number!\n");
			exit(1);
		}

		if(NThreads.isSet())
		{
			nthreads = NThreads.getValue();
			printf("Parser> Using %d threads.\n",nthreads);
		}

	}
	catch ( ArgException& e )
	{ std::cout << "  Error->" << e.error() << " " << e.argId() << std::endl; }

}

// Computes the harmonic energy of "mol" by using the provided force constants matrix "decint"
double molenergy(Macromolecule *mol,float *coord,twid *decint,int nipa)
{
	float *coord2;
	double energy=0.0;
	int k;
	mol->coordMatrix(&coord2); // get single row coordinates from current Macromolecule

	for(int i=0; i<nipa; i++)
	{
		k = 3*decint[i].k;
		energy += decint[i].C * ( pow(coord[k]-coord2[k],2) + pow(coord[k+1]-coord2[k+1],2) + pow(coord[k+2]-coord2[k+2],2) );
	}

	free(coord2);
	return(energy);
}

// Exhaustive search routine for exhaustive sampling
//  amps --> Array of requested ranges
//  n --> Number of dimensions
//  is --> Array of indices (must be initialized to zeroes)
bool exhaustiver(Amp *amps, int n, int *is)
{
	//
	// 0 0 0 0
	// 1 0 0 0
	// 2 0 0 0
	// 0 1 0 0
	// 1 1 0 0
	// 2 1 0 0
	// 0 2 0 0
	// 1 2 0 0
	// 2 2 0 0
	// 0 0 1 0
	// 1 0 1 0
	// 2 0 1 0
	// ...
	//

	for(int x=0; x<n; x++) // From current
	{
		if( is[x] < amps[x].s - 1 ) // If current dimension is not in the last element
		{
			is[x]++; // just increments current index
			return true; // and exits "true" (to continue iterations)
		}
		else // If last element
			if(x != n-1) // If current is not the last element
				is[x] = 0; // reset current index
			else
				return false; // exits "false" (forever!)
	}

	return false; // this should not be used ever (avoid compiler complaining...)
}

