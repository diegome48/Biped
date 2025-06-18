#ifndef DIRECT_STATE_MANIPULATION
#define DIRECT_STATE_MANILULATION

#include <stdexcept>
#include <casadi/casadi.hpp>

namespace nlp
{
	// Translates all COMs at all points downwards (global coordinates) 
	// by height
	// Inputs:
	//	- X: state matrix
	//  - height: positive number representing the distance to be sunk
	inline void sink(casadi::DM& X, double height)
	{
		if (height == 0)
			return;
		if (height < 0)
			throw std::runtime_error("sink function expects a positive height argument.");
		const int seg_count = static_cast<int>(X.size1() / 13);
		for (int i = 0; i < par::N; ++i)
		{
			for (int b = 0; b < seg_count; ++b)
			{
				X(7 * b + 1, i) -= height;
			}
		}
	}
}

#endif // !DIRECT_STATE_MANIPULATION
