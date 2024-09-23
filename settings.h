#ifndef SETTINGS_H
#define SETTINGS_H

#include <map>
#include <string>

#include "helpers/debug_macros.h"

namespace par
{
	const static std::map<std::string, std::string> dirs
	{
		{ "X", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\X.txt" },
		{ "U", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\U.txt" },
		{ "L", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\L.txt" },
		{ "R", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\R.txt" },
		{ "g", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\g.txt" },
		{ "report", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\report.json" },
		{ "con", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\con_mod.txt" },
		{ "dyn_error", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\dyn_error.txt" },
		{ "grf", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\grf.txt" },
		{ "params", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\results\\raw\\params.json" },
		{ "tracking", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Desktop\\tools for OC\\pixar initial guess\\pixar_com.json" },
		{ "body", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Documents\\CasADi\\Biped\\older models\\triangle_nodes.json" }
	};

	using DM = casadi::DM;
	using DMDict = casadi::DMDict;

	constexpr bool read_time = false;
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

	// Are ground reaction forces computed strictly to their physical models?
	// If false smoothing terms are used to avoid discontinuities.
	constexpr bool strict_grf = true;

	namespace grf
	{
		constexpr double k = 1e4;
		constexpr double cv = 1e5;
		constexpr double ch = 1e4;
		constexpr double mu = 1.0;
		constexpr double zero = 1e-10;
		constexpr double k_min = 1e-7;
		constexpr double tan_steep = 1500;
	} // Namespace grf
} // Namespace par


#endif // !SETTINGS_H
