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
		{ "body", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Documents\\CasADi\\Biped\\body.json" },
		{ "mocap", "C:\\Users\\GW10SX\\OneDrive - Aalborg Universitet\\Documents\\CasADi\\Biped\\mocap.json" }
	};

	using DM = casadi::DM;
	using Dict = casadi::Dict;
	using DMDict = casadi::DMDict;

	// Are we using motion capture data
	constexpr bool use_mocap = true;
	constexpr double distance = 1.0;

	// Maximum control torque (Nm)
	constexpr double max_control = 250;

	// Maximum allowed GRF to bodyweight ratio
	constexpr double max_grf_ratio = 5.0;

	// Defining feasible box for translational coordinates
	const static DM rlb = { -3.0, -0.5, -3.0 };
	const static DM rub = { 3.0, 3.0, 3.0 };

	// Are we normalizing quaternions before computing rotation matrices?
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

	// Forward dynamics integration
	enum fd_integration_method
	{
		euler,
		RK4
	};
	constexpr fd_integration_method fd_integration = RK4;
	constexpr int integration_substeps = 5;

	namespace grf
	{
		constexpr bool strict = true;
		constexpr double k = 5e3;
		constexpr double cv = 5e4;
		constexpr double ch = 5e4;
		constexpr double mu = 1.0;
		constexpr double zero = 1e-10;
		constexpr double tan_steep = 100;
		constexpr double abs_smooth = 1e-2;
	} // Namespace grf

	// NLP SOLVER PARAMS
	constexpr bool vector_constraints = true;
	const static std::string e_type = vector_constraints ?
		"error_vector" : "error_scalar";
	const static std::string fixed_variable_treatment = "make_constraint";
	const static std::string nlp_scaling_method = "gradient-based";
	constexpr int solver_max_iter = 2500;
	constexpr double dynamic_tolerance = vector_constraints ? 1e-1 : 1e-2;
	constexpr double constraint_tolerance = vector_constraints ? 1e-6 : 1e-12;
	constexpr double boundary_tolerance = vector_constraints ? 1e-4 : 1e-8;
	const static std::string solver = "ipopt";

	// Container for the NLP parameters
	const static Dict p_opts = {
		// { "iteration_callback", this->callback},
		// { "iteration_callback_step", 5 },
		{ "iteration_callback_ignore_errors", true },
		{ "expand", true},
		{ "print_time", false },
		{ "verbose_init", true },
		{ "warn_initial_bounds", true }
	};

	const static Dict s_opts = {
		{ "print_level", 5},
		{ "print_user_options", "yes"},
		// { "check_derivatives_for_naninf", "yes"},
		{ "fixed_variable_treatment", par::fixed_variable_treatment },
		{ "nlp_scaling_method", par::nlp_scaling_method },
		{ "print_frequency_time", 0 },
		{ "max_iter", par::solver_max_iter }
	};
} // Namespace par


#endif // !SETTINGS_H
