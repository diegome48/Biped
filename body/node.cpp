#include "node.h"
#include "body/params.h"
#include "helpers/linalg.h"

namespace body
{
	std::ostream& operator<<(std::ostream& out, const Node& n)
	{
		out << "Node: " << n.name;
		out << "\n\tsegment id: " << n.r_i.start / 7;
		out << "\n\trelative position: " << n.s;
		return out;
	}

	// Implementation of smooth minimum function using p norm
	// p-norm tends to max as p tends to infinity
	MX smin(const MX& a, const MX& b, bool strict=false)
	{
		if (strict)
			return fmin(a, b);
		return 0.5 * (a + b - sqrt(pow(a - b, 2) + grf::k_min));
	}

	// Smooth switch, returns approx 1 when x>>0, 0 otherwise
	// strict flag makes it into a step function
	MX sswitch(const MX& x, bool strict = false)
	{
		if (strict)
			return x > 0;
		return (1 + tanh(grf::tan_steep * x)) / 2;
	}

	// Coordinates of rdot INSIDE the v vector (not x)
	Slice Node::rdot_i_v() const
	{
		return Slice(
			this->rdot_i.start - 7 * this->seg_count,
			this->rdot_i.stop - 7 * this->seg_count
		);
	}

	// Coordinates of w INSIDE the v vector (not x)
	Slice Node::w_i_v() const
	{
		return Slice(
			this->w_i.start - 7 * this->seg_count,
			this->w_i.stop - 7 * this->seg_count
		);
	}

	Slice Node::v_i_v() const
	{
		return Slice(
			this->rdot_i_v().start,
			this->w_i_v().stop
		);
	}

	MX Node::A(const MX& x) const 
	{
		MX p = this->p(x);
		if (par::force_unit_quaternion)
			p = alg::normalize_quaternions(p);
		return alg::rotation_matrix(this->p(x)); 
	}
	
	MX Node::grf(const MX& x, bool strict) const
	{
		// TODO choice of GRF model currently hardcoded, should
		// be read from a config file instead.
		MX fy = grf_v_hunt_crossley(x, strict);
		MX fh = grf_h(x, fy, strict);
		// Force and torque at the center of mass
		MX f = vertcat(fh(0), fy, fh(1));
		MX n = cross(this->s, f);
		
		return vertcat(f, n);
	}

	MX Node::grf_v_diego_2024(const MX& x, bool strict) const
	{
		// Declaring variables with smooth dependent definition
		MX y = this->r(x)(1);
		MX v = this->rdot(x)(1);
		// Define switches: ON when y/vy negative
		// Currently unweighted
		MX sy = 1 - sswitch(y, strict);
		MX sv = 1 - sswitch(v, strict);
		// Force applied at the node
		MX fy = sy * (-grf::k * y - sv * grf::cv * v);
		return fy;
	}

	MX Node::grf_v_hunt_crossley(const MX& x, bool strict) const
	{
		// Declaring variables with smooth dependent definition
		MX y = this->r(x)(1);
		MX v = this->rdot(x)(1);
		// We kill k when there is no contact
		MX k = (1 - sswitch(y)) * grf::k;
		// Velocity is multiplied by k as well in the Hunt-Crossley model, so
		// we need to compensate
		constexpr double c = grf::cv / grf::k;
		// Force applied at the node
		MX fy = -k * y * (1 - c * v);
		return fy;
	}

	MX Node::grf_h(const MX& x, const MX& fy, bool strict) const
	{
		MX vh = this->rdot(x)(Slice(0, 3, 2));
		MX vh_norm = norm_2(vh);
		MX fh = smin(grf::mu * fy, grf::ch * vh_norm, strict) * (-vh/vh_norm);
		return fh;
	}
}