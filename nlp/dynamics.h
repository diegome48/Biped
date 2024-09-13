#ifndef DYNAMICS_H
#define DYNAMICS_H

// Implementation of multibody dynamics using CasADi
// Formulation as in Nikravesh

#include <casadi/casadi.hpp>

namespace dyn
{
	using namespace casadi;

	// Computes the b term in Nikravesh 11.49
	// Inputs:
	//	- Dictionary with fields
	//		"v": vector with system velocities at a single time
	// Outputs:
	//	- Dictionary with single field
	//		"b": b term as in Nikravesh 11.49
	extern Function b_functor;

	// Functor for the equation of the system.
	// Input:
	//	- Dictionary with fields
	//		"x":	  state vector of the system at a timestep, x = [q; v]
	//		"u":	  controls applied to the system at a timestep
	//		"l": reaction forces at a timestep
	// Output:
	//	- Dictionary with single field
	//		"xdot":	  time derivative of x
	extern Function system_equation;

	// Single-step integrator. Assumes t(i+1)-t(i) = (tf-t0)/N
	// Input:
	//	- Dictionary with fields
	//		"xt":	  state at current time
	//		"ut":	  controls applied to the system, dim. consistent with v
	//		"lt": reaction forces, dimensionally consistent with v
	// Output:
	//	- Dictionary with single entry
	//		"xn":	  next state of the system
	extern Function step_integrator;

	// Dynamic rule. The specific rule is defined in par::dyn_rule
	// Input:
	//	last (bool): is an explicit rule required (so only a point at ta is needed)
	// 
	// Output: Function with inputs
	//	- "xa" state at timestep ta
	//	- "xb" state at timestep tb = ta+1
	//  - "ua" controls at timestep ta
	//  - "ua" controls at timestep tb = ta+1 (if required by rule)
	//  - "la" lagrange multipliers at timestep ta
	//  - "la" lagrange multipliers at timestep tb = ta+1 (if required by rule)
	Function get_dynamic_rule(bool last=false);
}


#endif // !DYNAMICS_H
