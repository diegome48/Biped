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

	// Computes the differential velocity, this is the velocity computed by
	// differentiating the positional cordinates in X (as opposed to the
	// velocity variables in X).
	// Differentiation is linear.
	// Inputs:
	//  - X: state matrix. Rows corresponding to velocity are ignored.
	//  - add_padding: if true, the last timepoint is duplicated, so that the
	//		output velocities have the same columns as X.
	inline MX differential_velocity(const MX& X, bool add_padding = true)
	{
		MX V{ par::v_dim, par::N + add_padding - 1 };
		for (int t = 0; t < par::N - 1; ++t)
		{
			MX qa = X(Slice(0, par::q_dim), t);
			MX qb = X(Slice(0, par::q_dim), t + 1);
			MX qdot = (qb - qa) / par::h;
			V(Slice(), t) = alg::qdot_to_v(qa, qdot);
		}

		if (add_padding)
		{
			V(Slice(), par::N - 1) = V(Slice(), par::N - 2);
		}

		return V;
	}
	inline DM differential_velocity(const DM& X, bool add_padding = true)
	{
		return evalf(differential_velocity(MX(X), add_padding));
	}

	// Modifies the velocities in X so they are consistent with the positions
	// Velocities are approximated linearly, v = T * (qb-qa)/h
	inline void make_velocity_consistent(DM& X)
	{
		int q_dim = 7 * static_cast<int>(X.size1()) / 13;
		Slice vi = Slice(q_dim, X.size1());
		X(vi, Slice()) = differential_velocity(X, true);
	}

	// Sets the velocity components of X to zero
	inline void make_velocity_zero(DM& X) 
	{ 
		int x_dim = static_cast<int>(X.size1());
		int q_dim = 7 * x_dim / 13;
		X(Slice(q_dim, x_dim), Slice()) = 0;
	}

	// Translates the body in the vertical axis so that the vertical reaction 
	// forces in the ouput are equal to the vertical grf in the input plus the
	// vertical component of the provided residual forces
	inline void make_grf_consistent_by_sinking(DM& X, const DM& R)
	{
		for (int t = 0; t < par::N - 1; ++t)
		{
			double pen = R(1, t).scalar() / par::grf::k;
			for (int i = 0; i < par::system.seg_count; ++i)
				X(7 * i + 1, t) -= pen;
		}
		double pen = R(1, par::N - 2).scalar() / par::grf::k;
		for (int i = 0; i < par::system.seg_count; ++i)
			X(7 * i + 1, par::N - 1) -= pen;
	}
}

#endif // !DIRECT_STATE_MANIPULATION
