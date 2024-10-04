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

	// Weights for terms in the Mocap data tracking problem
	struct Weights
	{
		double grf{ 0.5 };
		double markers{ 0.5 };
	};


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

	// Mocap error: sum of {grf, marker}_tracking_error
	MX mocap_tracking_error(
		const MX& X,
		const Weights& w,
		const io::MocapData& mocap_data
	);
}

#endif // !COST_FUNCTIONS
