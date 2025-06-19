#include "nlp/problem.h"
#include "helpers/direct_state_manipulation.h"
#include <casadi/casadi.hpp>

int main()
{
	using namespace casadi;

	nlp::InverseKinematics ik{ false };
	ik.solve();

	DMDict guess = { {"X", ik.value("X")} };
	nlp::sink(guess["X"], 0.2);
	nlp::TrackerSettings flags{ false, par::GrfTrack::vertical, true };
	nlp::MocapDataTracker static_tracker{ flags, guess };
	static_tracker.solve();

	guess["X"] = static_tracker.value("X");
	flags.dynamic = true;
	nlp::MocapDataTracker dynamic_tracker{ flags, guess };
	dynamic_tracker.solve();
}