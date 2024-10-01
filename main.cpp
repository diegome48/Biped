#include "nlp/problem.h"
#include <casadi/casadi.hpp>

int main()
{
	using namespace casadi;

	nlp::MocapDataTracker static_tracker{ false };
	static_tracker.solve();

	DMDict guess{ par::linear_guess };
	guess["X"] = static_tracker.value("X");

	nlp::MocapDataTracker dynamic_tracker{ true };
	dynamic_tracker.set_initial_guess(guess);
	dynamic_tracker.solve();
}