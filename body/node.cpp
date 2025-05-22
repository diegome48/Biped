#include <cmath>
#include "node.h"
#include "settings.h"
#include "helpers/linalg.h"

namespace body
{
	std::ostream& operator<<(std::ostream& out, const Node& n)
	{
		out << "Node (" << n.name << ")";
		out << "\nsegment id: " << n.r_i.start / 7;
		out << "\nrelative position: " << n.get_s();
		return out;
	}

	// Implementation of a smooth absolute function using the logarithm of a
	// hyperbolic cosine.
	// Taken from the NMSM group/pipeline
	MX sabs(const MX& x)
	{
		constexpr double c = par::grf::abs_smooth;
		if (par::grf::strict)
			return abs(x);
		return c * log(cosh(x / c)) + c * log(2);
	}

	// Implementation of smooth min/max function using p norm
	// p-norm tends to max as p tends to infinity
	MX smin(const MX& a, const MX& b)
	{
		if (par::grf::strict)
			return fmin(a, b);
		return 0.5 * (a + b - sabs(a-b));
	}

	MX smax(const MX& a, const MX& b)
	{
		if (par::grf::strict)
			return fmax(a, b);
		return 0.5 * (a + b + sabs(a - b));
	}

	// Smooth switch, returns approx 1 when x>>0, 0 otherwise
	// strict flag makes it into a step function
	MX sswitch(const MX& x)
	{
		if (par::grf::strict)
			return x > 0;
		return (1 + tanh(par::grf::tan_steep * x)) / 2;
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

	// Computes translational coordinates in global ref.

	MX Node::r(const MX& X) const
	{
		MX r = MX(3, X.size2());
		for (int col = 0; col < X.size2(); ++col)
		{
			MX r_cm = X(this->r_i, col);
			MX A = this->A(X(Slice(), col));
			r(Slice(), col) = r_cm + mtimes(A, this->s);
		}
		return r;
	}

	MX Node::p(const MX& X) const 
	{
		MX p = MX(4, X.size2());
		for (int col = 0; col < X.size2(); ++col)
			p(Slice(), col) = X(this->p_i, col);
		return p; 
	}

	MX Node::rdot(const MX& X) const
	{
		MX rdot = MX(3, X.size2());
		for (int col = 0; col < X.size2(); ++col)
		{
			MX A = this->A(X(Slice(), col));
			MX w = this->w_com(X(Slice(), col));
			MX vrot = mtimes(A, cross(w, this->s));
			MX vcom = X(this->rdot_i, col);
			rdot(Slice(), col) = vrot + vcom;
		}
		return rdot;
	}

	MX Node::w_com(const MX& X) const
	{ 
		MX w = MX(3, X.size2());
		for (int col = 0; col < X.size2(); ++col)
			w(Slice(), col) = X(this->w_i, col);
		return w;
	}

	MX Node::A(const MX& x) const
	{
		MX p = this->p(x);
		if (par::force_unit_quaternion)
			p = alg::normalize_quaternions(p);
		return alg::rotation_matrix(this->p(x)); 
	}
	
	MX Node::Aji(const MX& x, const Node& n) const 
	{
		return mtimes(this->A(x).T(), n.A(x)); 
	}

	MX Node::grf(const MX& X, const MX& v_offset) const
	{
		// TODO choice of GRF model currently hardcoded, should
		// be read from a config file instead.
		MX grf = MX(6, X.size2());
		MX offset = MX(X.size1(), 1);
		for (int col = 0; col < X.size2(); ++col)
		{
			MX x = X(Slice(), col);
			offset(this->r_i) = v_offset * this->A(x)(Slice(), 1);
			MX fy = grf_v_nmsm(x + offset);
			MX fh = grf_h(x, fy);
			// Force and torque at the center of mass
			MX f = this->array_weight * vertcat(fh(0), fy, fh(1));
			MX n = cross(this->s, f);
			grf(Slice(), col) = vertcat(f, n);
		}
		return grf;
	}

	MX Node::grf_v_diego_2024(const MX& x) const
	{
		// Declaring variables with smooth dependent definition
		MX y = this->r(x)(1);
		MX v = this->rdot(x)(1);
		// Define switches: ON when y/vy negative
		// Currently unweighted
		MX sy = 1 - sswitch(y);
		MX sv = 1 - sswitch(v);
		// Force applied at the node
		MX fy = sy * (-par::grf::k * y - sv * par::grf::cv * v);
		return fy;
	}

	MX Node::grf_v_hunt_crossley(const MX& x) const
	{
		// Declaring variables with smooth dependent definition
		MX y = this->r(x)(1);
		MX v = this->rdot(x)(1);
		// We kill k when there is no contact
		MX k = (1 - sswitch(y)) * par::grf::k;
		// Velocity is multiplied by k as well in the Hunt-Crossley model, so
		// we need to compensate
		constexpr double c = par::grf::cv / par::grf::k;
		// Force applied at the node
		MX fy = -k * y * (1 - c * v);
		return fy;
	}

	MX Node::grf_v_nmsm(const MX& x) const
	{
		// Declaring variables with smooth dependent definition
		MX y = this->r(x)(1);
		MX v = this->rdot(x)(1);
		// Effective y
		MX y_eff = 0.5 * (y - sabs(y));
		// Velocity is multiplied by k as well in the Hunt-Crossley model, so
		// we need to compensate
		constexpr double c = par::grf::cv / par::grf::k;
		// Force applied at the node
		MX fy = - par::grf::k * y_eff * (1 - c * v);
		return fy;
	}

	MX Node::grf_h(const MX& x, const MX& fy) const
	{
		MX vh = this->rdot(x)(Slice(0, 3, 2));
		MX vh_norm = norm_2(vh) + par::grf::zero;
		MX fh = smin(par::grf::mu * fy, par::grf::ch * vh_norm) * (-vh/vh_norm);
		return fh;
	}

	void Node::set_vertical_offset(const MX& new_offset)
	{
		this->s(1) += new_offset - this->vertical_offset;
		this->vertical_offset = new_offset;
	}

	std::vector<DM> rectangular_grid(const DM& o, const DM& x, const DM& y, int nx, int ny)
	{
		std::vector<DM> rs;
		for (int k = 0; k < nx * ny; ++k)
			rs.push_back(o + (k % nx) * x + (k / nx) * y);
		return rs;
	}
}