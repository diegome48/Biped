#ifndef PARAMETERS_H
#define PARAMETERS_H

// Parameters and configuration related to the Body (only known at runtime)

#include <vector>
#include <casadi/casadi.hpp>
#include "settings.h"
#include "body/body.h"
#include "helpers/io.h"
#include "helpers/linalg.h"
#include "helpers/debug_macros.h"

namespace par
{
	using DM = casadi::DM;
	using DMDict = casadi::DMDict;
	using Slice = casadi::Slice;

	// Mocap: MocapData containing the experimental measures relevant to the 
	// simulation
	const static io::MocapData mocap_data = use_mocap ?
		io::MocapData::from_json(dirs.at("mocap")) : 
		io::MocapData{};
	
	// Time-vector populated for convenience
	const static std::vector<double> t = use_mocap ? 
		alg::linspace(0.0, mocap_data.T, mocap_data.N) :
		alg::linspace(0.0, 1.0, 256);
	const static double ti = t.front();
	const static double tf = t.back();

	// Number of time points and time-delta
	const static int N = static_cast<int>(t.size());
	const static double h = (tf - ti) / N;

	// Accessing/creating the Body physical system
	static body::Body& system = body::Body::access(dirs.at("body"));

	// Dimensions of the different states and controls
	const static int q_dim = 7 * system.seg_count;		// Number of positional states
	const static int v_dim = 6 * system.seg_count;		// Number of velocity states
	const static int x_dim = q_dim + v_dim;				// Number of states
	const static int u_dim = system.u_dim;				// Number of controls
	const static int l_dim = system.constraint_count;	// Number of physical constraints
	const static int r_dim = system.res_dim;			// Number of residual controls

	// Bound vectors of the controls
	const static DM ulb = - max_control * DM::ones(u_dim);
	const static DM uub =   max_control * DM::ones(u_dim);

	// Maximum grf modulus
	const static double max_grf = max_grf_ratio * 9.81 * system.get_mass();
	
	const static DM trivial_single_q{ 1, 1, -1, 1, 0, 0, 0};
	const static DM trivial_Q = DM::repmat(trivial_single_q, system.seg_count, N);
	const static DM trivial_V = DM::ones(6*system.seg_count, par::N);
	// Trivial guess (doesn't follow joint constraints)
	const static DMDict trivial_guess
	{
			{"X", DM::vertcat({trivial_Q, trivial_V})},
			{"U", DM::ones(u_dim, N - 1)},
			{"L", DM::ones(l_dim, N - 1)},
			{"R", DM::ones(r_dim, N - 1)}
	};

	// Cost function's normalization constant
	const static double control_norm = 1 / (max_control / 2.0);
	const static double length_norm = 1 / 5.0;
	const static double vel_norm = length_norm * (tf - ti);
} // namespace par

#endif /* PARAMETERS_H */