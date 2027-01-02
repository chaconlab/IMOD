/************************************************************************
*                              iNMA                                     *
*************************************************************************
* This program was developed by: (c) Jose Ramon Lopez-Blanco (Mon),     *
* Jose Ignacio Garzon and Pablo Chacon.                                 *
* CSIC-IQFR's Structural Bioinformatics Group (2004-2011)               *
* URL: http://chaconlab.org                                             *
*************************************************************************
*                                                                       *
*   Interface example tool to implement easily NMA computations in      *
*   Internal Coordinates (IC) using different Coarse-Graining (CG)      *
*   models for Proteins. Also, Protein/DNA/RNA (w/wo HETATM) systems    *
*   are allowed in the Heavy Atom (HA) representation.                  *
*   It takes into account Muliple-Chains and outputs Internal           *
*   Coordinates Normal Modes at different CG-levels.                    *
*                                                                       *
*************************************************************************
* REQUIRED LIBRARIES: libnma, libpdb2, libtools, lapack and blas        *
*************************************************************************
* This program is free software; you can redistribute it and/or modify  *
* it under the terms of the GNU General Public License as published by  *
* the Free Software Foundation; either version 2 of the License, or     *
* (at your option) any later version.                                   *
************************************************************************/

#include <stdio.h> // needed by some compilers
#include <string>
#include <cli/CmdLine.h> // chacon::CmdLine, on top of TCLAP
#include "libnma/include/libnma_misc.h" // Mon's NMA Internal Coordinates related library
#include "libnma/include/libnma_io.h" // Mon's NMA Input-Output library
#include "libnma/include/libnma_cg.h" // Mon's NMA Coarse-Graining library
#include "libnma/include/libnma_kinetic.h" // Mon's NMA Kinetic Energy Matrix library
#include "libnma/include/libnma_hessian.h" // Mon's NMA Hessian Matrix library
#include "libnma/include/libnma_diag.h" // Mon's LAPACK Diagonalization function calls

// --------------------------------------------------------------------------------------------------
// 1) Internal coordinates NMA Initialization routine.
// --------------------------------------------------------------------------------------------------
// It returns the selected CG Macromolecule needed by "inma" routine.
//	fpdb     --> Input, Protein/DNA/RNA (with/without HETATM) structure (PDB format).
//	model    --> Input, Coarse-Graining model: 1=C5 2=HA
//	type     --> Input, Include Chi dihedral angle: 0=No 2=Yes
//	p_size   --> Output, Number of considered Degrees of Freedom (DoFs)
//	p_nat    --> Output, Number of atoms/pseudo-atoms considered in selected CG-model.
//	p_props  --> Output, some precomputed IC properties.
//	p_unat   --> Output, more precomputed IC properties.
//	p_addrot --> Output, even more precomputed IC properties.
//  nomodel  --> Input, Disable CG model creation (input PDB == CG-model) (default= false). (optional)
//	verb     --> Input, verbose level (default= none). (optional)
Macromolecule *inma_init( char *fpdb, int model, int type,
		      int *p_size, int *p_nat, tri **p_props, int **p_unat, bool **p_addrot, bool nomodel=false, int verb=0 );

// --------------------------------------------------------------------------------------------------
// 2) Internal coordinates NMA routine.
// --------------------------------------------------------------------------------------------------
//  modes  --> Output, eigenvalues and eigenvectors arrays.
//	mol    --> Input, Properly Coarse Grained molecule (obtained from "inma_init")
//	coord  --> Input/Output, Atomic Cartesian coordinates; a linear array: (x1,y1,z1,x2...,zN)
//	nevec  --> Input, Number of normal modes requested.
//	model  --> Input, Coarse-Graining model: 1=C5 2=HA
//	type   --> Input, Include Chi dihedral angle: 0=No 2=Yes
//	size   --> Input, Number of considered Degrees of Freedom (DoFs)
//	nat    --> Input, Number of atoms/pseudo-atoms considered in selected CG-model.
//	props  --> Input, previously precomputed IC properties.
//	unat   --> Input, more precomputed IC properties.
//	addrot --> Input, even more precomputed IC properties. (optional)
//	verb   --> Input, verbose level (by default none). (optional)
void inma( double **modes, Macromolecule *mol, float *coord, int nevec, int model, int type, int size, int nat,
       tri *props, int *unat, bool *addrot=NULL, int verb=0 );

/*==============================================================================================*/
int main( int argc, char * argv[] )
{
	char version[]="1.01"; // version code (25/04/2011)
	bool save_dh = true; // true --> save Internal Coordinates modes

	printf("main>\nmain> Internal coordinates Normal Mode Analysis testing tool v%s\nmain>\n",version);

	// Command line: <pdb> <#modes>, as before; -h/--help and -v/--version come
	// from chacon::CmdLine.
	std::string pdb_path;
	int nevec = 0; // Number of computed modes
	{
		chacon::CmdLine cmd("inma", "Internal coordinates Normal Mode Analysis testing tool", version);
		TCLAP::UnlabeledValueArg<std::string> Pdb("pdb", "PDB input file", true, "", "pdb", cmd);
		TCLAP::UnlabeledValueArg<int> Modes("modes", "number of modes to compute", true, 0, "modes", cmd);
		cmd.parse(argc, argv);
		pdb_path = Pdb.getValue();
		nevec = Modes.getValue();
	}

	// INPUT PARAMETERS (DEFINED BY USER)
	int model = 2; // Input Coarse-Graining model: 1=C5 2=HA
	int type = 0;
	bool nomodel = false; // true --> Avoids CG-model building from input model.
	int verb = 2; // verbose level

	// INITIALIZATION
	// --------------------------------------------------------------------------------------------
	Macromolecule *mol; // Output macromolecule
	int size; // Output, number of Internal Coordinates (Dofs)
	int nat; // Output, number of atoms in the CG-model
	tri *props; // Aux
	int *unat; // Aux
	bool *addrot; // Aux
	mol = inma_init( pdb_path.data(), model, type, &size, &nat, &props, &unat, &addrot, nomodel, verb);
	// --------------------------------------------------------------------------------------------

	// iNMA
	// --------------------------------------------------------------------------------------------
	double *modes[2]; // Eigenvalues[0] and Eigenvectors[1]
	float *coord = NULL; // Your input Cartesian coordinates (3N sized array).
	                     // (coord=NULL, then coord will be taken from "mol")
	inma( modes, mol, coord, nevec, model, type, size, nat, props, unat, addrot, verb);
	// --------------------------------------------------------------------------------------------

	// Saving Internal Coordinates Eigenvectors ("ptraj" format)
	if(save_dh)
	{
		char dummy_string[]="inma_ic.evec"; // Output CG-model PDB file
		printf("main> Saving the %d modes (Internal Coordinates): %s\n",nevec,dummy_string);
		save_ptraj_modes(dummy_string, size, 0, nevec, modes[0], modes[1], false); // Save modes ptraj
	}

	printf("main>\nmain> Good luck!\n");
	free(modes[0]);
	free(modes[1]);
	free(props);
	free(unat);
	free(addrot);
	delete mol; // the read Macromolecule itself (the C5/HA models are built in place)
	exit(0);
}
/*==============================================================================================*/

// 1) Internal coordinates NMA Initialization routine.
Macromolecule *inma_init( char *fpdb, int model, int type,
    int *p_size, int *p_nat, tri **p_props, int **p_unat, bool **p_addrot, bool nomodel, int verb )
{
	bool nomass_switch = false; // true --> Constant mass for every atom (=1.0)
	bool savemodel_switch = true; // true --> save CG-model input PDB
	char dummy_string[]="inma_model.pdb"; // Output CG-model PDB file

	// Loading residues from templates (mandatory!)
	init_aminoacids();

	// READING INPUT PDB
	if(verb > 1)
		printf( "init> Reading PDB file: %s\n",fpdb );
	Macromolecule *molr = new Macromolecule( fpdb );
	molr->readPDB(fpdb);
	if(verb > 0)
		molr->info(stdout); // Showing PDB info. (Chains, Segments, Residues, Atoms)

	Macromolecule *mol;
	if(!nomodel) // BUILDING CG-MODEL
	{
		// DELETING HYDROGEN ATOMS
		if(verb > 1)
			printf( "init> Removing hydrogen atoms (if any)\n" );
		molr->delete_hydrogens();

		// FORMATING PDB (SORTING ATOMS)
		if(verb > 1)
			printf( "init> Formatting residues names\n" );
		molr->format_residues();

		// SETTING COARSE-GRAINING MODEL
		switch(model)
		{
		case 1: // C5 model (3BB2R-model)
			if(verb > 1)
				printf( "init> Coarse-Graining model: C5-model (3BB2R)\n");
			mol = molr;
			if(!nomodel) // Makes 3BB2R model only if necessary.
			{
				// CREATES a 3BB2R reduced model
				//     Each residue is represented by 3 backbone atoms and 2 side-chain atoms.
				//     Thus, 3 dihedral angles are needed for each residue (phi, psi, chi).
				//     There are a few exceptions: for Ala, Gly and Pro.
				//     (first and last residues will not have Phi and Psi, respectively)
				if(verb > 1)
					printf("init> Creating C5 reduced model (3BB2R):\n");
				cg_3BBR2(mol, nomass_switch, nomass_switch);
			}
			else
				if(verb > 1)
					printf("init> Warning, skipped C5-model creation.\n");
			break;
		case 2: // Heavy-Atom
			if(verb > 1)
				printf( "init> Coarse-Graining model: Heavy-Atom\n");
			mol = molr;
			if(!nomodel)
				mass_FA(mol, nomass_switch); // sets masses
			else
				if(verb > 1)
					printf("init> Warning, skipped HA-model creation.\n");
			break;
		default:
			printf("init> Sorry invalid CG-model (%d), forcing exit!\n",model);
			exit(1);
			break;
		}
	}
	else // SKIP CG-MODEL BUILDING
		mol = molr; // the readed Macromolecule will be the used one!
		            // WARNING: In this case ATOMIC MASSES WILL BE TAKEN FROM PDB "OCCUPANCY"

	if( !(type==0 || type==2) )
	{
		printf("init> Sorry Type (Chi/NoChi) (%d), forcing exit!\n",type);
		exit(1);
	}

	// Saving current model
	if(savemodel_switch)
	{
		mol->writePDB( dummy_string ); // NO-renumber the PDB
		printf( "init> Saved Coarse-Graining model: %s\n",dummy_string);
	}

	// Initializing some internal coords. related residue properties
	// (# atoms, # units, # internal coordinates, etc...)
	properMFA(mol,p_props,p_unat,type,model);

	// Computing Total number of degrees of freedom (hessian matrix rank)
	pdbIter *iter = new pdbIter( mol, true, true, true, true ); // iter to screen fragments (residues)

	int num_res = 0, num_atoms = 0;
	num_atoms = *p_nat = iter->num_atom(); // Get CG-model number of atoms
	num_res = iter->num_fragment(); // Get number of residues
	if(verb > 1)
	{
		printf( "init> Selected model residues: %d\n", num_res );
		printf( "init> Selected model (pseudo)atoms: %d\n", num_atoms );
	}

	// Theoric number of DoFs= 3*T + 3*R -6 + Dihedral
	int size=0, old_size=0, seg_atoms=0;
	for( iter->pos_fragment = 0; !iter->gend_fragment(); iter->next_fragment() ) // screen residues
		size += (*p_props)[iter->pos_fragment].nan; // Each residue may have different number of dihedral-angles!
	if(verb > 1)
		printf( "init> Number of Dihedral angles: %d\n", size );
	old_size = size;
	for( iter->pos_segment = 0; !iter->gend_segment(); iter->next_segment() ) // screen segments
	{
		seg_atoms = (iter->get_segment())->num_atoms();
		if(seg_atoms > 1)
			size += 6;
		else
			size += 3;
	}
	if(verb > 1)
		printf( "init> Rotational/Translational ICs (Non-Eckart): %d\n", size-old_size );
	size -= 6; // Eckart conditions
	if(verb > 1)
		printf( "init> Predicted number of ICs (Eckart): %d\n", size );

	// Creates two auxiliar arrays with segment properties (needed due to fixing):
	//   addrot[#seg] --> true, if 3 additional rotations should be added due to fixing.
	//   effseg[#seg] --> <int>, with the number of "effective segment" for #seg.
	// (Allocates memory itself, if it's needed)
	int *effseg=NULL; // Effective segment indices
	*p_size = seg_props(mol, *p_props, NULL, model, type, p_addrot, &effseg);
	if(verb > 1)
		printf( "init> Number of ICs predicted by seg_props(): %d\n", size );

	if(size<=0)
	{
		printf("init> Sorry invalid size (%d), forcing exit!\n",size);
		exit(1);
	}

	delete iter;
	free(effseg);
	return(mol); // Output the Coarse-Grained Macromolecule
}

// 2) Internal coordinates NMA routine.
void inma( double **modes, Macromolecule *mol, float *coord, int nevec, int model, int type, int size, int nat,
		      tri *props, int *unat, bool *addrot, int verb )
{
	bool notors_switch = false; // true --> Disables TORSional springs addition (hessianMDHx)
	float cte_k0 = 1.0;
	float x0 = 3.8;
	float power = 6.0;
	float cutoff_k0 = 10;

	float pos[3]; // atom position
	int i;

    // Checking
	if(nevec > size)
	{
		printf("inma> Sorry, more eigenvectors requested (%d) than available (%d), forcing maximum.\n",nevec,size);
		nevec = size;
	}
	else if(nevec <= 0) // checking
    {
    	printf("inma> Error, invalid number of eigenvectors requested %d!\nForcing exit!\n",nevec);
    	exit(1);
    }

	// You only save what you compute!
	if(verb > 1)
		printf( "inma> Number of computed modes: %d\n", nevec);

	// Getting coordinates single row (pseudo-atom model)
	pdbIter *iter2 = new pdbIter( mol ); // Iterator to screen atoms
	bool own_coord = (coord == NULL); // coordMatrix() allocates them below: free at the end
	if(coord == NULL) // then get coordinates directly from Macromolecule
	{
		if(verb > 1)
			printf ("inma> Getting coordinates single row (pseudo-atom model)\n");
		mol->coordMatrix( &coord );
	}
	else // Otherwise, coordinates will be taken from input "coord"
		for ( iter2->pos_atom = 0; !iter2->gend_atom(); iter2->next_atom() )  // screens all-atoms
		{
			pos[0] = coord[iter2->pos_atom * 3];
			pos[1] = coord[iter2->pos_atom * 3 + 1];
			pos[2] = coord[iter2->pos_atom * 3 + 2];
			( iter2->get_atom() )->setPosition(pos); // set atom position
		}

	// Shifting coordinates to their Center of Mass (Computing the CoM)
	// The structure should be centered on its CoM in order
	// to compute Kinetic-energy and Hessian Matrices.
	double mtot = 0.0;
	double mta = 0.0;
	double rd[3];
	rd[0] = rd[1] = rd[2] = 0.0;
	for ( iter2->pos_atom = 0; !iter2->gend_atom(); iter2->next_atom() )  // screens all-atoms
	{
		mta = ( iter2->get_atom() )->getPdbocc(); // Load mass from occupancies...
		mtot += mta;
		// Sum(mass*coord) before putting the CoM at 0
		rd[0] += mta * coord[iter2->pos_atom * 3];
		rd[1] += mta * coord[iter2->pos_atom * 3 + 1];
		rd[2] += mta * coord[iter2->pos_atom * 3 + 2];
	}
	delete(iter2);
	rd[0] /= mtot;
	rd[1] /= mtot;
	rd[2] /= mtot;
	if(verb > 1)
		printf( "inma> Mass %12.8f Center %.8f %.8f %.8f --> to 0,0,0\n", mtot, rd[0], rd[1], rd[2] );
	// Shifting CoM into origin
	for(int k = 0; k < nat; k++)
	{
		coord[k * 3] -= rd[0];
		coord[k * 3 + 1] -= rd[1];
		coord[k * 3 + 2] -= rd[2];
	}

	// CREATING CONTACTS LIST (Hookean-springs)
	twid *decint;
	int nipa;
	if(verb > 1)
		printf("inma> Creating pairwise interaction potential:\n");
	// "decint" stores the ipas-list
	if( !(decint = ( twid * ) malloc( 1 * sizeof( twid ) ) ) )
	{
		printf("Sorry, \"decint\" memory allocation failed!\n");
		exit(1);
	}

	// INVERSE EXPONENTIAL (power of distance for contact matrix)
	// Making Interacting Pair of (non-virtual) Atoms (ipas)
	make_ipas_new0(mol, &decint, &nipa, (float) cutoff_k0 );
	if(verb > 1)
		printf("inma> Inverse Exponential (%d nipas) cutoff= %.1f, k= %f, x0= %.1f\n",nipa,cutoff_k0,cte_k0,x0);
	for(int i=0; i<nipa; i++)
		decint[i].C = inv_exp(cte_k0,decint[i].d,x0,power); // setting Force Constants

	// BUILDING HESSIAN MATRIX (packed storage)
	double *hess_tr = NULL; // if NULL, hessianMFAx allocates memory; otherwise it should be pre-allocated!
	if(verb > 1)
	{
		printf("inma> Packed-Hessian/Kinetic matrices mem.= %.3f MB (rank= %d)\n",((float)sizeof(double)*size*(size+1)/2)/(1024*1024),size);
		printf("inma> Fast Hessian Matrix Building O(n^2) [hessianMFAx()]\n");
		fflush(stdout);
	}
	hessianMFAx(mol,decint,nipa,size,coord,&hess_tr,props,unat,type,model,NULL,addrot);
	free(decint); // free contact list

	// Adds torsional springs to a previously built hessian matrix (triangular packing)
	// (ec.5) from:   Lu, Poon and Ma. J.Chem. Theory Comput. 2006, 2, 464-471.
	if(!notors_switch)
		hessianMDHx(mol,props,hess_tr,1.0,size,NULL,addrot);

	if(verb > 2)
		show_matrix(hess_tr, size, "Hessian Matrix (F) hess_tr:");

	// BUILDING KINETIC ENERGY MATRIX (packed storage)
	double *mass_tr = NULL; // if = NULL, kineticMFAx allocates memory; otherwise it should be pre-allocated!
	if(verb > 1)
		printf ("inma> Fast Kinetic-Energy matrix Building O(n^2) [kineticMFAx()]\n");
	fflush(stdout);
	kineticMFAx( mol, coord, props, size, &mass_tr, type, model, NULL, addrot ); // H-matrix (triangular)
	fflush(stdout);

	if(verb > 2)
		show_matrix(mass_tr, size, "Kinetic Energy Matrix (H) mass_tr:");

	// Shifting CoM back to initial position
	for(int k = 0; k < nat; k++)
	{
		coord[k * 3] += rd[0];
		coord[k * 3 + 1] += rd[1];
		coord[k * 3 + 2] += rd[2];
	}

	// Allocating eigenvector storage memory "hess_matrix"
	double *eigvec = NULL;
	// double precission eigenvectors
	if(verb > 1)
		printf("inma> Eigenvector matrix mem. = %.3f MB\n",((float)sizeof(double)*size*nevec)/(1024*1024));
	if( !( eigvec = (double *) malloc(size*nevec * sizeof(double)) ) )
	{
		printf("Sorry, unable to allocate Eigenvectors memory!!! Try a lower \"nevec\".\nForcing exit!!!\n\n");
		exit(1);
	}
	// "eigvec" initialization
	for(i=0; i<size*nevec; i++)
		eigvec[i]=0.0;

	// Eigenvalue memory allocation & initialization
	double *eigval; // DOUBLE PRECISION

	if(verb > 1)
		printf("inma> Allocating eigenvalues memory.\n");
	if( !( eigval  = (double *) malloc(size * sizeof(double)) ) )
	{
		printf("Sorry, unable to allocate Eigenvalue memory!!!\nForcing exit!!!\n\n");
		exit(1);
	}
	for(i=0; i<size; i++)
		eigval[i]=0.0; // initialization

	// DIAGONALIZATION
	if(verb > 1)
		printf("inma> Diagonalization, Lapack's DSPGVX()\n");
	fflush(stdout);
	diag_dspgvx(hess_tr, mass_tr, eigval, eigvec, size, nevec);
	free(hess_tr); // free Hessian
	free(mass_tr); // free Kinetic energy

	// Showing the first eigenvalues
	if(verb > 0)
	{
		int max=10;
		if(max > nevec)
			max = nevec;
		printf("inma> Showing the first %d eigenvalues:\n",max);
		printf("inma>\ninma> %4s %12s\n","MODE","EIGENVALUE");
		// double precision diagonalization
		for(i=0; i<max; i++)
			printf("inma> %4d %12.5e\n",i+1, eigval[i]);
		printf("inma>\n");
	}

	modes[0] = eigval;
	modes[1] = eigvec;
	if(own_coord)
		free(coord);
}
