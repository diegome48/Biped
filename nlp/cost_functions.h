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
	// Weights for terms in the Mocap data tracking problem
	struct Weights
	{
		double grf{ 0.5 };
		double markers{ 0.5 };
	};

	MX controls_squared(const MXDict& all_vars);

	// Tracking error: defines error between the states and data from markers
	// Error is the unweighted squared distance between the nodes computed from
	// X and the nodes provided in marker_data
	// If missing_marker_panic, throws error if a marker in marker_data is not
	// found in the system's nodes
	MX marker_tracking_error(const MXDict& all_vars,
		const io::matrix_dict& marker_data,
		bool missing_marker_panic = false);
	inline MX marker_tracking_error(const MXDict& all_vars,
		const io::MocapData& mocap_data,
		bool missing_marker_panic = false)
	{
		return marker_tracking_error(all_vars, mocap_data.markers, missing_marker_panic);
	}

	// Tracking error: defines error between GRF computed from X and grf in the
	// provided grf_data. Returns unweighted squared distance between the two
	// ground reaction forces (no moments)
	MX grf_tracking_error(const MXDict& all_vars, const io::matrix_dict& grf_data, bool only_vertical);
	inline MX grf_tracking_error(const MXDict& all_vars, const io::MocapData& mocap_data, bool only_vertical)
	{
		return grf_tracking_error(all_vars, mocap_data.grf, only_vertical);
	}

	// Mocap error: sum of {grf, marker}_tracking_error
	MX mocap_tracking_error(
		const MXDict& all_vars,
		const Weights& w,
		const io::MocapData& mocap_data,
		bool only_vertical_grf = true
	);
}

#endif // !COST_FUNCTIONS
