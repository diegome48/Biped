#ifndef SEGMENT_H
#define SEGMENT_H

#include <casadi/casadi.hpp>

#include "node.h"

namespace body
{
	using vdict = std::map<std::string, std::vector<double>>;
	using nodelocs = std::vector<std::pair<std::string, std::string>>;

	// Class holding physical properties of a segment.
	class Segment
	{
	private:
		std::vector<double> Jii;
		std::string name;
		DMDict x0;
		std::map<std::string, Node> nodes;

	public:
		// Segment's only constructor
		// Inputs:
		//	- seg_i (int): index of the segment, i.e. its order in the state matrix
		//  - name (str): name of the segment; needs to be unique
		//  - mass (double): mass of the segment in kg
		//  - Jii (DM): A DM 3-vector containing the diagonal elements of the inertia
		//		matrix in kg m^2; the inertia matrix must be expressed along the 
		//		main axes of the segment so that only in the diagonal are there 
		//		nonzero elements.
		//  - x0 (dict of DMs): Components of the initial state of the segment. The
		//		entries must contain
		//			"r": 3-vector representing the translational coordinates			
		//			"p": 3-vector representing the rotational coordinates (quaternions)
		//			"rdot": 3-vector representing the translational velocity vector
		//			"w": 3-vector representing the rotational velocity vector
		//  - nodes (map of Node s): Nodes rigidly attached to the segment
		Segment(int seg_i,
			std::string name,
			double mass,
			DM Jii,
			vdict x0,
			std::map<std::string, Node> nodes);

		const int index;
		const double mass;
		const std::string& get_name() const { return name; }

		// Returns a list containing the names of all associated nodes
		// If prefix=true, the segment name and an underscore character are
		// prefixed to the node names
		std::vector<std::string> get_node_names(bool prefixed = false) const;

		// Returns a Node reference by its name
		const Node& get_node(const std::string& node_name) const {return this->nodes.at(node_name);};
		Node& get_node(const std::string& node_name) {return this->nodes.at(node_name);};
		
		// Returns the Node reference associated to the center of mass of the Segment instance
		Node& get_com() { return this->get_node(this->name + "_com"); }
		const Node& get_com() const { return this->get_node(this->name + "_com"); }

		// COM state shortcuts
		inline const MX r(const MX& X) { return this->get_com().r(X); }
		inline const MX rdot(const MX& X) { return this->get_com().rdot(X); }
		
		// Computes the mass matrix, including inertia terms (Nikravesh 11.38)
		DM get_mass_matrix() const;
		// Computes the inverse of the mass matrix. The mass matrix is expected
		// to be diagonal
		DM get_inv_mass_matrix() const;

		// Extracts the positional coordinates from the initial state
		DM get_q0() const;
		// Extracts the velocity coordinates from the initial state
		DM get_v0() const;

		friend std::ostream& operator<<(std::ostream& out, const Segment& s);
	};

}


#endif // !SEGMENT_H
