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

	// SIMULATION PARAMETERS
	const static io::MocapData mocap_data = use_mocap ?
		io::MocapData::from_json(dirs.at("mocap")) : 
		io::MocapData{};

	const static std::vector<double> t = use_mocap ? 
		alg::linspace(0.0, mocap_data.T, mocap_data.N) :
		alg::linspace(0.0, 1.0, 256);
	
	const static int N = static_cast<int>(t.size());
	const static double ti = t.front();
	const static double tf = t.back();
	const static double h = (tf - ti) / N;

	// PHYSICAL SYSTEM
	static body::Body& system = body::Body::access(dirs.at("body"));
	const static int q_dim = 7 * system.seg_count;
	const static int v_dim = 6 * system.seg_count;
	const static int x_dim = q_dim + v_dim;
	const static int u_dim = system.u_dim;	// Number of controls
	const static int l_dim = system.constraint_count; // Number of physical constraints
	const static int r_dim = system.res_dim; // Total DOF of the residuals

	// Bound vectors of the controls
	const static DM ulb = - max_control * DM::ones(u_dim);
	const static DM uub =   max_control * DM::ones(u_dim);

	// Maximum grf modulus
	const static double max_grf = max_grf_ratio * 9.81 * system.get_mass();
	
	// PRESCRIPTION: where do we want our state?
	const static DM x0 = system.get_initial_state();

	// Initial guess (standing)
	const static DMDict standing_initial_guess
	{
			{"X", repmat(x0, 1, N)},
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