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

	// Tracking error: defines error between the states and data from markers
	// Error is the unweighted squared distance between the nodes computed from
	// X and the nodes provided in marker_data
	// If missing_marker_panic, throws error if a marker in marker_data is not
	// found in the system's nodes
	MX marker_tracking_error(const MX& X, 
		const io::matrix_dict& marker_data,
		bool missing_marker_panic = false);
	inline MX marker_tracking_error(const MX& X,
		const io::MocapData& mocap_data,
		bool missing_marker_panic = false)
	{
		return marker_tracking_error(X, mocap_data.markers, missing_marker_panic);
	}

	// Tracking error: defines error between GRF computed from X and grf in the
	// provided grf_data. Returns unweighted squared distance between the two
	// ground reaction forces (no moments)
	MX grf_tracking_error(const MX& X, const io::matrix_dict& grf_data);
	inline MX grf_tracking_error(const MX& X, const io::MocapData& mocap_data)
	{
		return grf_tracking_error(X, mocap_data.grf);
	}

	// TODO modify to make into weighted sum
	// Mocap error: sum of {grf, marker}_tracking_error
	MX mocap_tracking_error(const MX& X, const io::MocapData& mocap_data);

	// Height-only tracking error; same as tracking_error but ignoring
	// non-height components
	// Input:
	//	- X(MX): Complete state matrix
	//	- heights (dict of vectors): dictionary containing the node names
	//		as keys ("<segment>_<node>" format) and a vector of doubles with the
	//		heights as values. Keys not recognized as a node of the system are
	//		ignored with the exception of a "com" input, which is interpreted as
	//		the center of mass of the whole system.
	//	- warn_unrecognized (bool): the function throws warnings when an
	//		unrecognized node is passed in the heights argument. Note that a
	//		tracking file will typically include a time vector, which will not
	//		be recognized as a node.
	MX height_error(const MX& X, const vdict& heights, 
		bool warn_unrecognized = false);
}

#endif // !COST_FUNCTIONS
