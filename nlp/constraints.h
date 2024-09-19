#ifndef CONSTRAINTS_H
#define CONSTRAINTS_H

#include <casadi/casadi.hpp>

#include "body/params.h"
#include "body/node.h"

namespace nlp
{
	using namespace casadi;

	// Computes the dynamical constraints appliad at all relevant points.
	// Follows the integration scheme specified in par::int_scheme and 
	// implemented in dynamics.h/cpp
	// Inputs:
	//	- Dictionary with entries
	//		"X": system's state matrix
	//		"U": system's control matrix
	//		"L": lambda matrix
	// - return_conditionals: if true, returns conditional constraints, this is
	//		con == 0. Otherwise returns the numerical value of the constraints.
	// 
	// Outputs:
	//	- Vector with N-1 dynamic constraints
	std::vector<MX> dynamic_constraints(const MXDict& all_vars,
		bool return_conditionals = true);

	std::vector<MX> initial_state(const MXDict& all_vars, const DM& x0,
		bool return_conditionals = true);
	std::vector<MX> initial_state(const MXDict& all_vars, const DMDict& guess,
		bool return_conditionals = true);

	// A vector of equality constraints containing
	//		- Constraints at t0: x(0) = x0 and spherical, vertical, bounds on u
	//		- For other t, spherical, vertical constraints
	//		- Last pendulum height fixed to its max domain value
	//		- Last pendulum velocity set to 0
	// Input:
	//	- A dictionary with entries
	//		"X": System's state matrix
	//		"U": Controls matrix
	//		"L": Lambda matrix
	std::vector<MX> joint_constraints(const MXDict& all_vars,
		bool return_conditionals = true);

	// Modifies the velocities in X so they are consistent with the positions
	// Velocities are approximated linearly, v = T * (qb-qa)/h
	void make_velocity_consistent(DM& X);

	// Translates the body in the vertical axis so that the vertical reaction 
	// forces in the ouput are equal to the vertical grf in the input plus the
	// vertical component of the provided residual forces
	void make_grf_consistent(DM& X, const DM& R);

	// Constraints defining the sum of the squares of the quaternions to be 1.
	// Input:
	//	- A dictionary with entries
	//		"X": System's state matrix
	//		"U": Controls matrix
	//		"L": Lambda matrix
	std::vector<MX> quaternion_mod_constraints(const MXDict& all_vars,
		bool return_conditionals = true);

	// A vector of equality constraints containing the tasks of the simulation
	// Input:
	//	- A dictionary with entries
	//		"X": System's state matrix
	//		"U": Controls matrix
	//		"L": Lambda matrix
	std::vector<MX> task_constraints(const MXDict& all_vars, bool return_conditionals = true);

	// Constraint: there must be <distance> in the x axis between the first and
	// and last positions of the COM
	MX com_displacement(const MXDict& all_vars, double distance, bool return_conditional = true);

	// Constraint: the maximum vertical grf has to be less than par::max_grf
	std::vector<MX> limit_grf(const MXDict& all_vars);

	// A vector of inequality constraints restraining ground penetration
	// Forces the vertical component of all nodes to be positive
	// Input:
	//	- A dictionary with entries
	//		"X": System's state matrix
	//		"U": Controls matrix
	//		"L": Lambda matrix
	std::vector<MX> no_ground_penetration_constraints(const MXDict& all_vars,
		bool return_conditionals = true);

	// A vector containing all bound-type constraints
	// Input:
	//	- A dictionary with entries
	//		"X": System's state matrix
	//		"U": Controls matrix
	//		"L": Lambda matrix
	std::vector<MX> general_bounds(const MXDict& all_vars);

	// Constraints so that the node top has a y-component greater than bottom's.
	// Applied in the timepoints included by the range Slice
	std::vector<MX> on_top(const MXDict& all_vars,
		const body::Node& top,
		const body::Node& bottom,
		Slice range = Slice{ 0, par::N });
}

#endif // !CONSTRAINTS_H
