#include "nlp/problem.h"
#include <casadi/casadi.hpp>

void sink(casadi::DM& X, double height)
{
	for (int i = 0; i < par::N; ++i)
	{
		for (int b = 0; b < par::system.seg_count; ++b)
		{
			X(7 * b + 1, i) -= height;
		}
	}
}

int main()
{
	using namespace casadi;

	nlp::InverseKinematics ik{ false };
	ik.solve();

	DMDict guess = { {"X", ik.value("X")} };
	sink(guess["X"], 0.2);
	nlp::TrackerFlags flags{ false, true, false, true };
	nlp::MocapDataTracker static_tracker{ flags, guess };
	static_tracker.solve();

	guess["X"] = static_tracker.value("X");
	flags.dynamic = true;
	nlp::MocapDataTracker dynamic_tracker{ flags, guess };
	dynamic_tracker.solve();
}