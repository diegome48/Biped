#include "nlp/problem.h"
#include <casadi/casadi.hpp>

int main()
{
	using namespace casadi;
	nlp::MocapDataTracker static_tracker{ false };
	static_tracker.solve();
}