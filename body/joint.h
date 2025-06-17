#ifndef JOINT_H
#define JOINT_H

#include <casadi/casadi.hpp>
#include "node.h"

namespace body
{
	using namespace casadi;
	using vdict = std::map<std::string, std::vector<double>>;

	class Joint
	{
	public:
		// Implemented joints
		enum joint_type
		{
			spherical,
			universal,
			revolute,
			normal,
		};
		
		/* Vectors needed to define the rotational aspects of the joint;
		translational components are extracted from the nodes (see constructor)
		Vectors must be constant and expressed in the local coordinates of the
		jointed segments.
		Depending on the joint type, the struct must contain:
		 - Spherical joint
			no requirements

		- Universal and normal joint
			ni: vector on first segment
			nj: vector on second segment
			Expressed in global coordinates, ni * nj = 0

		- Revolute
			ni: vector on first segment, rotation occurs perpendicular to
				this vector		
		*/
		struct joint_vecs
		{
			DM ni;
			DM nj;
		};
		const joint_vecs vecs = { };
		const int dof = -1;										// Degrees of freedom of the joint
		const Slice u_slice = Slice(0, 0);						// Indices of controls to the joint
		const int seg_count = -1;								// Number of segments in the body
		const std::string name = "";							// Name of the joint
		const joint_type j_type = Joint::spherical;				// Joint type
		const std::pair<Node, Node> nodes = { Node(), Node() };	// Nodes of the joint in both segments


		// Joint's only constructor
		// Input:
		//	- name (str): name of the joint, only for debugging purposes
		//	- j_type (Joint::joint_type): type of the joint
		//	- nodes (Node pair): pair of nodes representing the same location
		//		in the two joined segments
		//  - vecs (DM dict): vectors needed to define the joint. Must contain
		//		an "ni" entry for revolute joints and a "ni" and "nj" entry for
		//		an universal joint.
		Joint(const std::string& name,
			const joint_type& j_type,
			const std::pair<Node, Node>& nodes,
			const vdict& vecs,
			const int u_index);

		// Computes constraints and constraint gradients related to the joint
		// Inputs:
		//	- Dictionary with single field
		//		"x": Single timepoint state
		// Outputs:
		//	- Dictionary with fields
		//		"Phi": vector with the actual joint constraint
		//		"B": gradient matrix of derivatives, see Nikravesh 11.49
		//		"gamma": vector with second derivative information, see Nikravesh 11.49
		const Function constraint;

		// Functor mapping the control variables to the resulting applied forces
		// Inputs:
		//	- Dictionary with fields
		//		"x": Single timepoint state
		//		"u": Control variables. Should be a vector of the same size as Joint::dof
		// Outputs:
		//	- Dictionary with fields
		//		"m": vector with the resulting moment in global coordinates
		//		"g_u": resulting applied generalized forces
		const Function control;

		// Calls control for each column in U and each column in X except the last
		// one, returns the corresponding control vectors as columns of a matrix
		MX control_ts(const MX& X, const MX& U) const;
		DM control_ts(const DM& X, const DM& U) const { return evalf(control_ts(MX(X), MX(U))); };
	};

	std::ostream& operator<<(std::ostream& out, const Joint& j);
}


#endif // !JOINT_H
