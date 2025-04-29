#include "nlp/problem.h"
#include <casadi/casadi.hpp>

int main()
{
	using namespace casadi;
	nlp::MocapDataTracker mocap_tracker{ false };
	mocap_tracker.solve();

	DM X = mocap_tracker.value("X");
	nlp::VerticalOffsetOptimization sole_problem{X};
	sole_problem.solve();
	
	DUMP(sole_problem.extract_vars());
}