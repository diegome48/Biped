#ifndef SETTINGS_H
#define SETTINGS_H

#include <map>
#include <string>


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
constexpr auto body_load_dir = "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Documents\\CasADi\\Biped\\body.json";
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

	constexpr bool read_time = false;
	constexpr bool strict_grf = true;	// Strict (non-smooth) grf?
	constexpr double distance = 1.0;


	// Maximum control force (N) and corresponding bounds
	constexpr double max_control = 250;

	// Maximum allowed GRF to bodyweight ratio
	constexpr double max_grf_ratio = 5.0;

	// Defining feasible box for translational coordinates
	const static DM rlb = { -3.0, -0.5, -3.0 };
	const static DM rub = { 3.0, 3.0, 3.0 };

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

	// Forward dynamics integration
	enum fd_integration_method
	{
		euler,
		RK4
	};
	constexpr fd_integration_method fd_integration = RK4;
	constexpr int integration_substeps = 5;
}


#endif // !SETTINGS_H
