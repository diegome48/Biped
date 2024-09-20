#ifndef LINALG_HELPER_H
#define LINALG_HELPER_H
// Helper functions related to the handling of matrices
#include <vector>
#include <cassert>
#include <casadi/casadi.hpp>

namespace alg
{
	using namespace casadi;

	constexpr int pos_dim = 7;
	constexpr int vel_dim = 6;

	// Computes the rotation matrix A from the Euler parameters/quaternions p
	inline const MX rotation_matrix(const MX& p)
	{
		const auto& e0 = p(0);
		const auto& e = p(Slice(1, 4));

		return (2 * pow(e0, 2) - 1) * MX::eye(3) +
			    2 * (mtimes(e, e.T()) + e0 * skew(e));
	}

	// Computes the L matrix from the euler parameters/quaternions p
	// Definition of L as in Nikravesh pg. 167
	inline MX L(const MX& p)
	{
		MX e0 = p(0);
		MX e = p(Slice(1, 4));

		return horzcat(
			-e,
			-skew(e) + e0 * MX::eye(3)
		);
	}

	// Computes the tangent matrix, i.e. the linear map from v to qdot
	// Built by stacking the linear maps (rdot, w) --> (rdot, pdot) for every
	// segment in the system
	inline MX tangent_matrix(const MX& q)
	{
		int seg_count = q.size1() / pos_dim;

		MX T = MX(q.size1(), vel_dim * seg_count);

		for (int i = 0; i < seg_count; ++i)
		{
			// Moving to the beginning of the relevant block
			int row = pos_dim * i;
			int col = vel_dim * i;

			// Assigning the relevant values to T:
			// rdot --> rdot map (identity)
			T(Slice(row, row + 3), Slice(col, col + 3)) = MX::eye(3);

			// w --> pdot map (see Nikravesh 175)
			MX p = q(Slice(row + 3, row + 7));
			T(Slice(row + 3, row + 7), Slice(col + 3, col + 6)) = 
				L(p).T() / 2.0;
		}

		return T;
	}

	inline DM tangent_matrix(const DM& q)
	{
		return evalf(tangent_matrix(MX(q)));
	}

	inline MX pdot_to_w(const MX& p, const MX& pdot)
	{
		return 2.0 * mtimes(L(p), pdot);
	}

	inline MX w_to_pdot(const MX& p, const MX& w)
	{
		return 0.5 * mtimes(L(p), w);
	}

	inline MX qdot_to_v(const MX& q, const MX& qdot)
	{
		int seg_count = q.size1() / pos_dim;
		MX v = MX(vel_dim * seg_count);

		for (int i = 0; i < seg_count; ++i)
		{
			// Moving to the beginning of the relevant block
			int q_i = pos_dim * i;
			int v_i = vel_dim * i;
			Slice p_i{ q_i + 3, q_i + 7 };
				// Copy rdots, transform w --> pdot
			v(Slice(v_i, v_i + 3)) = qdot(Slice(q_i, q_i + 3));
			v(Slice(v_i + 3, v_i + 6)) = pdot_to_w(q(p_i), qdot(p_i));
		}

		return v;
	}

	inline DM qdot_to_v(const DM& q, const DM& qdot) { return evalf(qdot_to_v(MX(q), MX(qdot))); }

	// Computes the rotation velocities w from the time derivative of the
	// quaternions, qdot. The quaternions q are also needed to compute the 
	// tangent matrix.
	inline MX v_to_qdot(const MX& q, const MX& v)
	{
		int seg_count = q.size1() / pos_dim;
		MX qdot = MX(q.size1());

		for (int i = 0; i < seg_count; ++i)
		{
			// Moving to the beginning of the relevant block
			int q_i = pos_dim * i;
			int v_i = vel_dim * i;
			Slice p_i{ q_i + 3, q_i + 7 };
			Slice w_i{ v_i + 3, v_i + 6 };
			// Copy rdots, transform pdot --> w
			qdot(Slice(q_i, q_i + 3)) = v(Slice(v_i, v_i + 3));
			qdot(p_i) = w_to_pdot(q(p_i), v(w_i));
		}

		return qdot;
	}

	inline DM v_to_qdot(const DM& q, const DM& v) { return evalf(v_to_qdot(MX(q), MX(v))); }

	// Computes a vector that is NOT PARALLEL to the argument vector
	inline DM guess_normal(const DM& n)
	{
		static const DM n_guess_a{ 1, 0, 0 };
		static const DM n_guess_b{ 0, 1, 0 };

		double dot_a = dot(n_guess_a, n).get_nonzeros()[0];
		double dot_b = dot(n_guess_b, n).get_nonzeros()[0];

		return (dot_a < dot_b) ? n_guess_a : n_guess_b;
	}

	// Computes an 3D ortonormal basis based on the 3D vector n1.
	// First vector of the basis is parallel to n1, right hand rule applies
	inline std::vector<DM> gram_schmidt(const DM& n1)
	{
		DM n1_unit = n1 / norm_2(n1);

		DM n_guess = guess_normal(n1);
		DM n2 = n_guess - n1 * dot(n_guess, n1);
		DM n2_unit = n2 / norm_2(n2);

		DM n3_unit = cross(n1_unit, n2_unit);
		return { n1_unit, n2_unit, n3_unit };
	}

	// If q is a quaternion (4-vector), returns the vector normalized by
	// its Euclidean norm.
	// If q is a position vector, returns a version of the quaternion vector 
	// with its quaternions normalized by their Euclidian norm
	inline MX normalize_quaternions(const MX& q)
	{
		assert(q.size2() == 1 && "non-column-vector passed to normalize_quaternions");
		if (q.size1() == 4) return q / norm_2(q);
		assert(q.size1() % 7 == 0 && "q must be either a quaternion or a position vector");
		MX q_hat{ q };
		for (int i = 0; i < q.size1() / 7; ++i)
		{
			Slice pi_ids = Slice(7 * i + 3, 7 * i + 7);
			q_hat(pi_ids) = normalize_quaternions(q(pi_ids));
		}
		return q_hat;
	}

	inline DM normalize_quaternions(const DM& q)
	{
		return evalf(normalize_quaternions(MX(q)));
	}

	// Computes N points linearly spaced between ti and tf.
	// ti is included, tf not
	inline std::vector<double> linspace(double ti, double tf, int N)
	{
		std::vector<double> v;
		double h = (tf - ti) / N;
		for (int i = 0; i < N; ++i)
			v.push_back(i * h + ti);
		return v;
	}

}
#endif // !LINALG_HELPER_H
