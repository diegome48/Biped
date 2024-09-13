#ifndef PARAMETERS_H
#define PARAMETERS_H

// Parameters needed for the simulation; all functions and methods are supposed
// to have access to the parameters defined here.
#include <map>
#include <string>
#include <vector>
#include <casadi/casadi.hpp>
#include "body/body.h"
#include "helpers/io.h"
#include "helpers/linalg.h"
#include "helpers/debug_macros.h"

constexpr auto x_save_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\X.txt";
constexpr auto u_save_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\U.txt";
constexpr auto l_save_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\L.txt";
constexpr auto r_save_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\R.txt";
constexpr auto g_save_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\g.txt";
constexpr auto report_save_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\report.json";
constexpr auto con_save_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\con_mod.txt";
constexpr auto dyn_error_save_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\dyn_error.txt";
constexpr auto grf_save_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\grf.txt";
constexpr auto param_save_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\params.json";
constexpr auto tracking_goal_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\tools for OC\\pixar initial guess\\pixar_com.json";
// onstexpr auto body_load_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Documents\\CasADi\\Biped\\pixar.json";
constexpr auto body_load_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Documents\\CasADi\\Biped\\triangle_nodes.json";
// constexpr auto body_load_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Documents\\CasADi\\Biped\\triangle_chain.json";
const static std::map<std::string, std::string> var_save_dirs
{
	{ "X", x_save_dir },
	{ "U", u_save_dir },
	{ "L", l_save_dir },
	{ "R", r_save_dir }
};

namespace par
{
	using DM = casadi::DM;
	using DMDict = casadi::DMDict;
	using Slice = casadi::Slice;

	// SIMULATION PARAMETERS
	constexpr bool read_time = false;
	const static std::vector<double> t = read_time ? 
		io::time(tracking_goal_dir) : 
		alg::linspace(0.0, 1.0, 256);
	const static int N = static_cast<int>(t.size());
	const static double ti = t.front();
	const static double tf = t.back();
	const static double h = (tf - ti) / N;
	const static double distance = 1.0;

	// PHYSICAL SYSTEM
	constexpr bool strict_grf = true;	// Strict (non-smooth) grf?
	const static body::Body& system = body::Body::access(body_load_dir, strict_grf);
	const int q_dim = 7 * system.seg_count;
	const int v_dim = 6 * system.seg_count;
	const int x_dim = q_dim + v_dim;
	const int u_dim = system.u_dim;	// Number of controls
	const int l_dim = system.constraint_count; // Number of physical constraints
	const int r_dim = system.res_dim; // Total DOF of the residuals
	
	// Maximum control force (N) and corresponding bounds
	constexpr double max_control = 250;
	const static DM ulb = - max_control * DM::ones(u_dim);
	const static DM uub =   max_control * DM::ones(u_dim);
	// Maximum grf modulus
	const static double max_grf = 4 * 9.81 * system.get_mass();
	// Defining feasible box for translational coordinates
	const static DM rlb = { -3.0, -0.5, -3.0 };
	const static DM rub = { 3.0, 3.0, 3.0 };
	
	// PRESCRIPTION: where do we want our state?
	const static DM x0 = system.get_initial_state();

	// Initial guess
	const static DM U_guess = DM(u_dim, N-1);
	const static DM L_guess = DM(l_dim, N-1);
	const static DM R_guess = DM(r_dim, N-1);
	const static DMDict standing_initial_guess
	{
			{"X", repmat(x0, 1, N)},
			{"U", U_guess},
			{"L", L_guess},
			{"R", R_guess}
	};

	static DMDict compute_linear_guess(const DM& x0)
	{
		DM x_first = x0;
		// We set the velocity to the avg velocity along the x-axis
		for (int i = 0; i < system.seg_count; ++i)
			x_first(q_dim + 6 * i) = distance / (tf-ti);
		
		// Last state is the same as initial, plus par::distance in the
		// x-axis
		DM x_last = x_first;
		for (int i = 0; i < system.seg_count; ++i)
			x_last(7 * i) += distance;

		DM X = DM(x_dim, N);
		for (int n = 0; n < N; ++n)
		{
			double a = (N - 1.0 - n) / (N - 1.0);
			double b = n / (N - 1.0);
			X(Slice(), n) = a * x_first + b * x_last;
		}

		return {
			{"X", X},
			{"U", U_guess},
			{"L", L_guess},
			{"R", R_guess}
		};
	}

	const static DMDict linear_guess = compute_linear_guess(x0);

	// Cost function's normalization constant
	const static double control_norm = 1 / (max_control / 2.0);
	const static double height_norm = 1.0 / (N * 4);
	const static double length_norm = 1 / 5.0;
	const static double vel_norm = length_norm * (tf - ti);

	// NLP SOLVER PARAMS
	constexpr bool force_unit_quaternion = true;

	// Implemented integration schemes for the dynamical constraint
	enum dynamic_rule
	{
		euler_forward,
		euler_midpoint,
		hermite_simpson
	};

	// Selected integration scheme
	constexpr dynamic_rule dyn_rule = hermite_simpson;
	constexpr bool vector_constraints = true;
	const static std::string e_type = vector_constraints ?
		"error_vector" : "error_scalar";
	//const static std::string solver = "sqpmethod";
	const static std::string solver = "ipopt";

	const static std::string fixed_variable_treatment = "make_constraint";
	const static std::string nlp_scaling_method = "gradient-based";
	constexpr int solver_max_iter = 2500;
	constexpr double dynamic_tolerance = vector_constraints ? 1e-1 : 1e-2;
	constexpr double constraint_tolerance = vector_constraints ? 1e-6 : 1e-12;
	constexpr double boundary_tolerance = vector_constraints ? 1e-4 : 1e-8;

	// Substeps for forward dynamics integration
	enum fd_integration_method
	{
		euler,
		RK4
	};
	constexpr fd_integration_method fd_integration = RK4;
	constexpr int integration_substeps = 5;
} // namespace par

#endif /* PARAMETERS_H */