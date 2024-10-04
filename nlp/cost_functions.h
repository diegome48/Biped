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

	// NOTE: Most cost functions will ask for all of the symbolic variables in
	// order to define constraints based on them. This argument will be called 
	// "all_vars" and it will be expected to contain the entries
	//	- "X": system's state matrix
	//	- "U": system's control matrix
	//	- "L": lambda matrix
	//	- "R": residual matrix
	// Unless otherwise specified, the arguments for the cost functions are 
	// "all_vars" and it will return a scalar MX containing the cost
	// constraints.

	// Cost function returning the unweighted sum of squared controls
	MX controls_squared(const MXDict& all_vars);

	// Tracking error: computes the difference between translational
	// coordinates in the states and in the data marker_data, returns the sum
	// of the squared euclidean distance over all markers
	MX tracking_error(const MX& X, const io::matrix_dict& marker_data);
}

#endif // !COST_FUNCTIONS
