#ifndef INTEGRATOR_HELPER_H
#define INTEGRATOR_HELPER_H

// Helper functions to integrate the system's state. Uses Casadi's numerical
// matrices (DM), which shouldn't be used for heavy load computations.
// Since we integrate the state from the controls alone, the system's function
// does not use lambda information.
// MEANT FOR SINGLE FORWARD PASSES SUCH AS INITIAL GUESS COMPUTATION, DO NOT
// PUT IN A LOOP

#include <string>
#include <casadi/casadi.hpp>

#include "params.h"

namespace integrate
{
	using namespace casadi;

	// Integrates the state for a set of controls U
	// The initial state par::x0, the timestep par::h and the number of
	// collocation points par::N are declared in params.h
	// Input:
	//		U: control values, a (control_dim, N) DM (numerical) array
	// Output:
	//		DM matrix representing the integrated state variables X
	DMDict integrate_all(const DM& U = par::U_guess);

	// Computes the modulus of the constraint violation (among all constraints)
	// along time for the provided state.
	DM constraint_mod(const DM& X);

	// Reads a numerical matrix stored in filename.
	// Matrix in the textfile must have the same format as in DM::to_file():
	// space between columns, newlines between rows
	// Input:
	//	- filename: string with the absolute path of the matrix file
	DM read_matrix(const std::string& filename);

	// Saves a state into files representing its corresponding matrices. Files
	// are located at the {x,u,l,con}_save_dir global variables.
	// Input:
	//	- state: state of the optimization problem, a matrix of dim(x) + dim(u)
	//		+ dim(l) rows and par::N rows where the system's state X, the
	//		controls U and the reaction forces L have been vertically appended
	void save_state(const DMDict& state);

	// Computes a feasible state by simulating the evolution of the system with
	// the specified controls.
	// Saves the computed state a the global constants {x,u,l,con}_save_dir
	// Inputs:
	//	- overwrite: if true, computes and writes the feasible state. If false,
	//		only computes the state if there are no files at x_save_dir
	//	- U: numerical values for the control matrix
	void compute_feasible_state(bool overwrite = false, const DM& U = par::U_guess);

	// Reads the state's submatrices from {x,u,l,con}_save_dir and returns them as
	// a dictionary. 
	DMDict load_last_state();

	// Approximates the velocity block of the state matrix X using the positional
	// block (Q)
	DM compute_V(const DM& q);
}

#endif // !INTEGRATOR_HELPER_H
