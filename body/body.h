#ifndef BODY_H
#define BODY_H

#include <map>
#include <vector>
#include <utility>

#include <casadi/casadi.hpp>

#include "joint.h"
#include "segment.h"
#include "node.h"

namespace body
{
	using namespace casadi;
	using vdict = std::map<std::string, std::vector<double>>;
	using jdict = std::map<std::string, Joint>;
	using sdict = std::map<std::string, Segment>;
	using nodelocs = std::vector<std::pair<std::string, std::string>>;
	
	struct body_input
	{
		sdict segments;
		jdict joints;
		nodelocs grf_nodes;
		nodelocs periodic_nodes;
		nodelocs residual_nodes;
	};

	// Class Body represents a set of rigid bodies and the joints and forces that
	// act on and between them.
	// Body follows a singleton pattern so that there is at most one instance of
	// Body at any point, which is accessed by the static function "access".
	// The system that Body represents is specified in a json file, whose
	// location is passed to the "access" function.
	class Body
	{
	private:
		sdict segments;
		jdict joints;
		DM gravity_force;
		MX grf_vertical_offset = 0.0;

		nodeview grf_nodes;
		
		// Function that maps a vector of controls (u) to the corresponding 
		// generalized forces, g
		MX g_u(const MX& x, const MX& u) const;

		// Extracts all residuals from all residual nodes. Output is a column
		// vector where all the residual nodes 6-vector residuals have been
		// vertically concatenated.
		MX residuals(const MX& x) const;

		// Builds a functor that will compute applied forces
		friend Function build_app_forces(const Body& body);

		// Only (private) constructor and destructor, not intended to be
		// acessed directly (Singleton pattern, see access() method)
		Body(const body_input& in);
		~Body() = default;

	public:
		int u_dim;
		int seg_count;
		int constraint_count;
		int res_dim;

		const nodeview periodic_nodes;
		const nodeview residual_nodes;

		// Returns a view to all nodes in all segments
		nodeview get_all_nodes();

		// Computes the total mass of the Body
		double get_mass() const;

		// Computes the generalized mass matrix of the system
		// As defined in Nikravesh 11.38
		DM get_mass_matrix() const;

		// Computes the inverse of the mass matrix (see get_mass_matrix)
		DM get_inv_mass_matrix() const;

		// Extracts and concatenates the inital states of all segments into a
		// column vector, initial system state x0
		const DM get_initial_state() const;

		// Const reference to all segments contained in the body
		const sdict& get_all_segments() const { return this->segments; }

		// Const reference to all joints contained in the body
		const jdict& get_joints() const { return this->joints; }

		// Const reference to all GRF-perceiving nodes
		const nodeview& get_grf_nodes() const { return this->grf_nodes; }
		
		// Reference to the center of mass nodes
		nodeview get_com_nodes();

		// Finds a reference of a node by name input.
		// Format must be "<segment_name>_<node_name>"
		const Node& get_node(const std::string& seg_node);

		// Finds a node in the body only by the node's name.
		// The function looks over all nodes in the body, use get_node if the
		// segment's name is known.
		// Returns null pointer when there is no match
		const Node* find_node(const std::string& node_name);
		
		// Does the body contain the provided node?
		// Format must be "<segment_name>_<node_name>"
		bool contains_node(const std::string& seg_node);

		// Function that computes the TOTAL ground reaction force, this is the
		// sum of grf over all the grf-marked nodes.
		MX grf(const MX& x) const;
		DM grf(const DM& x) const { return evalf(this->grf(MX(x))); }

		// Computes the LEFT/RIGHT components fo the GRF, this is the sum over
		// all GRF nodes starting with "l"/"r"
		MX grf_side(const MX& x, bool left) const;
		DM grf_side(const DM& x, bool left) const { return evalf(this->grf_side(MX(x), left)); }

		// Computes the center of mass of the body
		MX com(const MX& X) const;
		DM com(const DM& X) const { return evalf(this->com(MX(X))); }

		// Computes the velocity of the center of mass of the body
		MX com_v(const MX& X);
		DM com_v(const DM& X) { return evalf(this->com_v(MX(X))); }
		
		// Returns the center of mass of the right/left foot
		MX rfoot(const MX& X);
		DM rfoot(const DM& X) { return evalf(this->rfoot(MX(X))); }
		MX lfoot(const MX& X);
		DM lfoot(const DM& X) { return evalf(this->lfoot(MX(X))); }

		// Computes the minimum height across all Node s in the Body instance
		double minimum_height(const DM& X);
		
		// Functor that computes applied forces.
		// Inputs:
		//	- Dictionary with only field
		//		"u": control vector
		//		"r": residual vector (only if residuals are specified)
		// Outputs:
		//	- Dictionary with single field
		//		"g": applied forces (no constraint forces)
		Function app_forces;

		// Functor that computes the vector of all constraints
		// Inputs:
		//	- Dictionary with fields
		//		"q": vector with positional coordinates
		//		"v": vector with velocity coordinates
		// Outputs:
		//	- Dictionary with single field
		//		"Phi":	constraint vector
		Function Phi;

		// Computes the B matrix of all constraints as in Nikravesh 11.49
		// Inputs:
		//	- Dictionary with fields
		//		"q": vector with positional coordinates
		//		"v": vector with velocity coordinates
		// Outputs:
		//	- Dictionary with single field
		//		"B": applied forces (no constraint forces)
		Function B;

		// Computes the gamma vector of all the constraints as in Nikravesh 11.49
		// Inputs:
		//	- Dictionary with fields
		//		"q": vector with positional coordinates
		//		"v": vector with velocity coordinates
		// Outputs:
		//	- Dictionary with single field
		//		"gamma": cross velocity terms in constraint 2nd time derivative
		Function gamma;

		// Computes the accelerations in the system
		// Inputs:
		//	- Dictionary with fields
		//		"g":	vector of applied generalized forces
		//		"b":	vector containing inertia terms as in Nikravesh 11.49
		//		"l":	vector of reaction forces 11.49
		//		"B":	constraint jacobian as in Nikravesh 11.49
		// Outputs:
		//	- Dictionary with single field
		//		"vdot":	 accelerations (time derivative of the v vector)
		Function acceleration_functor;

		// Checks if the initial state x0 specified in body_load_dir is feasible
		// Compares the euclidean norm of the constraint vector (Phi) to a provided
		// tolerance tol
		// If x0 is not feasable and print_on_fail is true, prints the norm of the
		// constraints and the Phi vector.
		bool initial_state_feasibility(double tol, 
			bool print_on_fail = true) const;

		// Evaluates joint-costraint violations bigger than tol at x and
		// reports them
		void report_joint_violation(DM& x, double tol) const;

		// Gives the vertical offset a scalar value
		void set_vertical_offset(const MX& offset);
		void set_vertical_offset(const DM& offset) { this->set_vertical_offset(MX(offset)); }
		void set_vertical_offset(double offset){ this->set_vertical_offset(MX(offset)); }

		// Vertical offset getter
		inline MX get_vertical_offset() { return this->grf_vertical_offset; }
		
		// Singleton pattern-related
		Body(Body& other) = delete; // no copying
		Body(Body&& other) = delete; // no copying
		void operator=(const Body&) = delete; // no assigning

		// Body´s singleton access function. On the first call it will construct
		// the unique instance and return a reference to it
		static Body& access(const std::string& filename);
	};
}

#endif // !BODY_H
