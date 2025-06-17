#ifndef NODE_H
#define NODE_H

#include <casadi/casadi.hpp>
#include <map>
#include <vector>
#include <functional>

#include "settings.h"

namespace body
{
	using namespace casadi;
	double weight_from_name(const std::string& node_name);

	// Class representing a point in a (rigid) segment
	// Holds the local, constant location in the segment's ref. system,
	// and can compute the node's coordinates in the global reference system
	// if given the segment's global coordinates.
	class Node
	{
	private:
		MX vertical_offset = 0.0;
		DM s_initial = {};
	
	public:
		const std::string name = "";
		const double array_weight = 1.0;

		const int seg_count = -1;

		// Indices of the vectors defining the state, inside a state vector
		const Slice r_i = Slice();
		const Slice p_i = Slice();
		const Slice rdot_i = Slice();
		const Slice w_i = Slice();

		Node() {};
		Node(std::string name,
			int seg_i,
			int seg_count,
			DM s) :
			name(name),
			seg_count(seg_count),
			array_weight(weight_from_name(name)),
			s_initial(s),
			r_i(Slice(7 * seg_i, 7 * seg_i + 3)),
			p_i(Slice(7 * seg_i + 3, 7 * seg_i + 7)),
			rdot_i(Slice(7 * seg_count + 6 * seg_i, 7 * seg_count + 6 * seg_i + 3)),
			w_i(Slice(7 * seg_count + 6 * seg_i + 3, 7 * seg_count + 6 * seg_i + 6)) {}

		// Node::s getter
		MX s() const;

		// Coordinates of rdot INSIDE the v vector (not x)
		Slice rdot_i_v() const;

		// Coordinates of w INSIDE the v vector (not x)
		Slice w_i_v() const;

		// Coordinates of the node's v_i vector INSIDE the v vector
		Slice v_i_v() const;

		// Computes translational coordinates in global ref.
		MX r(const MX& X) const;
		DM r(const DM& X) const { return evalf(this->r(MX(X))); }

		// Extracts quaternions
		MX p(const MX& X) const;
		DM p(const DM& X) const { return evalf(this->p(MX(X))); }

		// Computes translational velocity of the node (not the com)
		MX rdot(const MX& X) const;
		DM rdot(const DM& X) const { return evalf(this->rdot(MX(X))); }

		// Extracts rotational velocities (of the center of mass)
		MX w_com(const MX& X) const;

		// Computes rotational matrix
		MX A(const MX& x) const;
		DM A(const DM& x) const { return evalf(this->A(MX(x))); }

		// Computes rotational matrix relative to other Node's reference
		MX Aji(const MX& x, const Node& n) const;

		// Computes (smooth) numerical model of grf
		// Accepts optional vertical offset (in local coordinates)
		MX grf(const MX& X) const;
		DM grf(const DM& x) const { return evalf(this->grf(MX(x))); }

		// Computes vertical component of the grfs, Diego 2024 model
		MX grf_v_diego_2024(const MX& x) const;

		// Computes an optionally smooth Hunt and Crossley 1975 model for grf
		MX grf_v_hunt_crossley(const MX& x) const;

		// Computes a grf model based on the NMSM group grf model
		// It is a Hunt Crossley model with a smoothing based on a smooth
		// version of an absolute function
		MX grf_v_nmsm(const MX& x) const;
	
		// Computes the horizontal component of the GRFs, given the vertical force
		// The model is a horizontal damper limited by a Coulomb friction
		// Returns a 2D vector containing x and z coordinates
		MX grf_h(const MX& x, const MX& fy) const;

		// Sets the vertical offset, updating Node::s as well
		void set_vertical_offset(const MX& new_offset) { this->vertical_offset = new_offset; }
	};

	// Computes the posiitons of nodes in a rectangular grid.
	// Inputs:
	//	- o (DM): origin of the grid
	//	- x, y (DM): length, width axes of the grid, normal between them
	//	- nx, ny (int): number of grid edges along the x, y axes
	// Outputs:
	//	- 1D array of 3D vectors. Each element is the position of a node in
	//		the grid. Elements are ordered by lowest to highest x, and by
	//		lowest to highest y.
	std::vector<DM> rectangular_grid(const DM& o, const DM& x, const DM& y, int nx, int ny);

	inline double weight_from_name(const std::string& node_name)
	{
		// If not part of an array, return default weight
		if (node_name.find("grfarray") == std::string::npos)
			return 1.0;
		
		// Otherwise, find the number of nodes in array, N, and return 1/N
		auto start = node_name.find('-') + 1;
		auto length = node_name.length() - start;
		double N = std::stod(node_name.substr(start, length));
		return 1.0 / N;
	}

	std::ostream& operator<<(std::ostream& out, const Node& n);
	using nodeview = std::vector<std::reference_wrapper<Node>>;

}
#endif // !NODE_H
