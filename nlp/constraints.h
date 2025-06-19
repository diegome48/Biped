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
	// functions are "all_vars" and it will return a vector containing a set of
	// constraints.
	// If the constraint is "static", meaning that 2nd Newton's law is not 
	// applied, then all_vars still needs to be provided but it only needs to 
	// contain an entry for X.
	// The state vector X will have (par::)N columns, each corresponding to a 
	// time step, and 13 rows per segment defined in body.json, 7 for 
	// positional and 6 for velocity variables.
	// U, L and R are all technically controls and therefore will have N-1 rows,
	// since no control is applied at the last timestep.
	// The control matrix is expected to have as many rows as the degrees of
	// freedom in the system.
	// Each column of the lambda matrix contains the Lagrange multipliers for
	// the corresponding timestep. The number of rows is therefore the number of
	// scalar constraints with assigned reaction forces, i.e. quite likely, the 
	// degrees of freedom restricted by the joints.
	// Depending on the nature of the constraint it might evaluate all points or
	// avoid the last. Therefore the output will typically have N or N-1 
	// elements, correspondingly.
	// Functions building equality constraints will have an optional flag 
	// called "return_conditionals". If true, the function will return 
	// constraints expressed as casadi comparisons, otherwise the numerical 
	// values will be returned. Bear in mind that nonzero numerical values 
	// always evaluate to true.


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

	// A vector of equality constraints containing the tasks of the simulation
	std::vector<MX> task_constraints(const MXDict& all_vars, bool return_conditionals = true);

	// Constraint: there must be <distance> in the x axis between the first and
	// and last positions of the COM
	MX com_displacement(const MXDict& all_vars, double distance, bool return_conditional = true);

	// Constraint: the grf modulus has to be less than par::max_grf
	std::vector<MX> bounded_grf(const MXDict& all_vars);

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
	// If max_error <= 0, returns the tracking errors. If max_eror > 0, returns
	// the conditional expressions error^2 < max_error^2
	std::vector<MX> track_grf(const MXDict& all_vars,
		bool only_vertical = false,
		double max_error = -1,
		const MocapData& data = par::mocap_data);

	// Constraints velocity to be 0 (useful for static optimization)
	std::vector<MX> zero_velocity(const MXDict& all_vars, bool return_conditionals = true);

	// Constraints the state velocity V (lower columns of X) to be equal to the differential velocity,
	// as computed from Q. Qdot is computed using simple Euler forward.
	std::vector<MX> consistent_velocity(const MXDict& all_vars, bool return_conditionals = true);
}

#endif // !CONSTRAINTS_H
