#include "nlp/problem.h"
#include <casadi/casadi.hpp>

int main()
{
	using namespace casadi;
	nlp::InverseKinematics fd;
	fd.solve();
	DM X = fd.value("X");
	nlp::make_velocity_consistent(X);
	
	nlp::InverseDynamics id{ X };
	id.solve();
	DMDict guess = id.extract_vars();

	nlp::MocapDataTracker tracker{};
	tracker.set_initial_guess(guess);
	tracker.solve();
}