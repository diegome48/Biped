#include "nlp/problem.h"
#include <casadi/casadi.hpp>

int main()
{
	using namespace casadi;
	nlp::InverseKinematics fd;
	fd.solve();
	auto guess = fd.extract_vars();
	nlp::InverseDynamics id{ guess.at("X") };
	id.solve();
}