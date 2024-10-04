#include "nlp/problem.h"
#include <casadi/casadi.hpp>

int main()
{
	using namespace casadi;
	nlp::InverseKinematics ik;
	ik.solve();
	DMDict guess{ ik.extract_vars() };

	nlp::Weights w{ 1.0, 0.0 };
	nlp::MocapDataTracker static_tracker{ false, w };
	static_tracker.set_initial_guess(guess);
	static_tracker.solve();
}