#include "nlp/problem.h"
#include <casadi/casadi.hpp>

int main()
{
	using namespace casadi;

	nlp::MocapDataTracker mocap_tracker;
	mocap_tracker.set_initial_guess(guess);
	mocap_tracker.solve();
}