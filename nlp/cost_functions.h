#ifndef COST_FUNCTIONS
#define COST_FUNCTIONS

#include <map>
#include <string>
#include <vector>

#include <casadi/casadi.hpp>
#include "helpers/io.h"

namespace nlp
{
	using namespace casadi;
	using vdict = std::map<std::string, std::vector<double>>;

	// Cost function of the optimization problem
	// Input:
	//	- Dictionary (MXDict) with entries
	//		"X": System state matrix (par::x_dim, par::N)
	//		"U": Control matrix (par::control_dim, par::N)
	//		"U": System state matrix (par::con_dim, par::N)
	// Output:
	//	- "cost": symbolic expression of the cost
	MX controls_squared(const MXDict& all_vars);

	MX com_heights_squared(const MXDict& all_vars);

	// Tracking error: computes the difference between translational
	// coordinates in X and XR for every segment and at every timestep,
	// returns the sum of all scalar differences squared
	MX tracking_error(const MX& X, const io::matrix_dict& marker_data);

	// Height-only tracking error; same as tracking_error but ignoring
	// non-height components
	MX height_error(const MX& X, const vdict& heights);
}

#endif // !COST_FUNCTIONS
