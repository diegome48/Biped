#ifndef CONSTRAINTS_H
#define CONSTRAINTS_H

#include <casadi/casadi.hpp>

#include "body/params.h"
#include "body/node.h"
#include "helpers/io.h"

namespace nlp
{
	using namespace casadi;
	using io::MocapData;
	using io::matrix_dict;
	// NOTE: Most constraint-building functions will ask for all of the symbolic
	// variables in order to define constraints based on them. This argument
	// will be called "all_vars" and it will be expected to contain the entries
	//	- "X": system's state matrix
	//	- "U": system's control matrix
	//	- "L": lambda matrix
	//	- "R": residual matrix
	// Unless otherwise specified, the arguments for constraint-building
	// functions are "all_vars" and it will return a vector containing the 
	// constraints.
	// The constraint vector will have N-1 elements for most functions, as
	// constraints typically affect every point in time except the first, if
	// constraining states, or the last, if constraining controls.
	// Functions building equality constraints will have an optional flag called
	// "return_conditionals". If true, the function will return constraints
	// expressed as casadi comparisons, otherwise the numerical values will be
	// returned (true by default)


	// Computes the dynamical constraints applied at all relevant points.
	// Follows the integration scheme specified in par::dyn_rule and 
	// implemented in dynamics.h/cpp
	std::vector<MX> dynamic_constraints(const MXDict& all_vars,
		bool return_conditionals = true);
	std::vector<DM> dynamic_constraints(const DMDict& all_vars,
		bool return_conditionals = true);

	// Builds the constraint forcing the initial state of the system
	// Inputs:
	std::vector<MX> initial_state(const MXDict& all_vars, const DM& x0,
		bool return_conditionals = true);
	inline std::vector<MX> initial_state(const MXDict& all_vars, const DMDict& guess,
		bool return_conditionals = true)
	{
		return initial_state(all_vars, guess.at("X")(Slice(), 0), return_conditionals);
	}

	// Computes the constraints enforcing the joints in the system
	std::vector<MX> joint_constraints(const MXDict& all_vars,
		bool include_first_point = true,
		bool return_conditionals = true);

	// Constraints defining the sum of the squares of the quaternions to be 1.
	std::vector<MX> quaternion_mod_constraints(const MXDict& all_vars,
		bool return_conditionals = true);

	// Modifies the velocities in X so they are consistent with the positions
	// Velocities are approximated linearly, v = T * (qb-qa)/h
	void make_velocity_consistent(DM& X);

	// Translates the body in the vertical axis so that the vertical reaction 
	// forces in the ouput are equal to the vertical grf in the input plus the
	// vertical component of the provided residual forces
	void make_grf_consistent(DM& X, const DM& R);

	// A vector of equality constraints containing the tasks of the simulation
	std::vector<MX> task_constraints(const MXDict& all_vars, bool return_conditionals = true);

	// Constraint: there must be <distance> in the x axis between the first and
	// and last positions of the COM
	MX com_displacement(const MXDict& all_vars, double distance, bool return_conditional = true);

	// Constraint: the maximum vertical grf has to be less than par::max_grf
	std::vector<MX> limit_grf(const MXDict& all_vars);

	// Computes all bound-type constraints
	// Bounds are specified in settings.h
	std::vector<MX> general_bounds(const MXDict& all_vars);

	// Constraints so that the node top has a y-component greater than bottom's.
	// Applied in the timepoints included by the range Slice
	std::vector<MX> on_top(const MXDict& all_vars,
		const body::Node& top,
		const body::Node& bottom,
		Slice range = Slice{ 0, par::N });

	// Constraints enforcing exact matching of GRF in data.
	// If vertical_only = false, matches the 3-vector of GRF, if true only the
	// vertical component
	std::vector<MX> track_grf(const MXDict& all_vars,
		const matrix_dict& data,
		bool only_vertical = false,
		bool return_conditional = true);
	inline std::vector<MX> track_grf(const MXDict& all_vars,
		const MocapData& data,
		bool only_vertical = false,
		bool return_conditional = true)
	{
		return track_grf(all_vars, data.grf, only_vertical, return_conditional);
	}

	// Constraints velocity to be 0 (useful for static optimization)
	inline std::vector<MX> zero_velocity(const MXDict& all_vars, bool return_conditionals = true)
	{
		const static Slice vi = Slice(par::q_dim, par::x_dim);
		std::vector<MX> cons;
		for (int t = 0; t < par::N; ++t)
		{
			MX vt = all_vars.at("X")(vi, t);
			cons.push_back(sumsqr(vt));
		}

		if (!return_conditionals)
			return cons;

		for (int i = 0; i < cons.size(); ++i)
		{
			cons[i] = (cons[i] == 0);
		}
		return cons;
	}

	// Constraints the state velocity V (lower columns of X) to be equal to the differential velocity,
	// as computed from Q. Qdot is computed using simple Euler forward.
	std::vector<MX> consistent_velocity(const MXDict& all_vars, bool return_conditionals = true);
}

#endif // !CONSTRAINTS_H
