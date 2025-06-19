#include "joint.h"
#include "node.h"
#include "helpers/linalg.h"

namespace body
{	

	int dof(Joint::joint_type j_type)
	{
		switch (j_type)
		{
		case Joint::spherical:
			return 3;
			break;
		case Joint::universal:
			return 2;
			break;
		case Joint::revolute:
			return 1;
			break;
		case Joint::normal:
			std::cerr << "A control for a normal (perpendicular) constraint hasn't been implemented" << std::endl;
			break;
		default:
			break;
		}
	}

	std::string j_type_repr(const Joint::joint_type type)
	{
		switch (type)
		{
		case Joint::spherical:
			return "spherical";
			break;
		case Joint::universal:
			return "universal";
			break;
		case Joint::revolute:
			return "revolute";
			break;
		case Joint::normal:
			return "normal";
			break;
		default:
			break;
		}
	}

	std::ostream& operator<<(std::ostream& out, const Joint::joint_type type)
	{
		out << j_type_repr(type);
		return out;
	}

	std::ostream& operator<<(std::ostream& out, const Joint& j)
	{
		out << "Joint: " << j.name << "; Type: " << j.type;
		return out;
	}

	Function get_spherical_functor(const Joint& joint)
	{
		// Inputs
		MX x = MX::sym("x", 13 * joint.seg_count, 1);
		// Output
		MX B = MX(3, 6 * joint.seg_count);

		const Node& ni = joint.nodes.first;
		MX Ai = ni.A(x);
		MX si_sk = skew(ni.s());

		const Node& nj = joint.nodes.second;
		MX Aj = nj.A(x);
		MX sj_sk = skew(nj.s());

		B(Slice(), ni.rdot_i_v()) = MX::eye(3);
		B(Slice(), ni.w_i_v()) = -mtimes(Ai, si_sk);
		B(Slice(), nj.rdot_i_v()) = -MX::eye(3);
		B(Slice(), nj.w_i_v()) = mtimes(Aj, sj_sk);

		MX Phi = ni.r(x) - nj.r(x);

		MX gamma = mtimes(
			Ai, mtimes(
				skew(ni.w_com(x)), mtimes(
					si_sk, ni.w_com(x)
				)
			)
		) - mtimes(
			Aj, mtimes(
				skew(nj.w_com(x)), mtimes(
					sj_sk, nj.w_com(x)
				)
			)
		);

		return Function("sph",
			{ x },
			{ B, Phi, gamma },
			{ "x" },
			{ "B", "Phi", "gamma" }
		);
	}

	Function get_normal_functor(const Joint& joint,
		std::pair<DM, DM> normal_vecs)
	{
		// Inputs
		MX x = MX::sym("x", 13 * joint.seg_count, 1);
		// Output
		MX B = MX(1, 6 * joint.seg_count);

		// Coordinate extraction
		Node node_i = joint.nodes.first;
		Node node_j = joint.nodes.second;

		const DM& ni = normal_vecs.first;
		MX wi_sk = skew(node_i.w_com(x));
		const DM& nj = normal_vecs.second;
		MX wj_sk = skew(node_j.w_com(x));

		MX Aji = node_i.Aji(x, node_j);
		MX Aji_dot = -mtimes(wi_sk, Aji) - mtimes(Aji, wj_sk);

		MX Phi = dot(ni, mtimes(Aji, nj));
		MX gamma_body = mtimes(wi_sk, Aji_dot) - mtimes(Aji_dot, wj_sk);
		MX gamma = dot(ni, mtimes(gamma_body, nj));
		B(0, node_i.w_i_v()) = -mtimes(nj.T(), mtimes(Aji.T(), skew(ni)));
		B(0, node_j.w_i_v()) = -mtimes(ni.T(), mtimes(Aji, skew(nj)));

		return Function("n",
			{ x },
			{ Phi, B, gamma },
			{ "x" },
			{ "Phi", "B", "gamma" }
		);
	}

	Function get_universal_functor(const Joint& joint)
	{
		// Input
		MX x = MX::sym("x", 13 * joint.seg_count, 1);

		// Spherical and normal constraint
		MXDict sph = get_spherical_functor(joint)({ {"x", x} });
		std::pair<DM, DM> normal_vecs { joint.vecs.ni, joint.vecs.nj };
		MXDict normal = get_normal_functor(joint, normal_vecs)({ {"x", x} });

		MX Phi = vertcat(sph.at("Phi"), normal.at("Phi"));
		MX B = vertcat(sph.at("B"), normal.at("B"));
		MX gamma = vertcat(sph.at("gamma"), normal.at("gamma"));

		return Function("universal",
			{ x },
			{ B, Phi, gamma },
			{ "x" },
			{ "B", "Phi", "gamma" }
		);
	}

	Function get_revolute_functor(const Joint& joint)
	{
		// Inputs
		MX x = MX::sym("x", 13 * joint.seg_count, 1);

		// Compute normal vectors
		std::vector<DM> normal_base = alg::gram_schmidt(joint.vecs.ni);
		std::pair<DM, DM> normal_vecs_1 {normal_base[0], normal_base[1]};
		std::pair<DM, DM> normal_vecs_2 {normal_base[0], normal_base[2]};

		// Spherical and normal constraint
		MXDict sph = get_spherical_functor(joint)({ {"x", x} });
		MXDict normal_a = get_normal_functor(joint, normal_vecs_1)({ {"x", x} });
		MXDict normal_b = get_normal_functor(joint, normal_vecs_2)({ {"x", x} });

		MX Phi = vertcat(sph.at("Phi"), normal_a.at("Phi"), normal_b.at("Phi"));
		MX B = vertcat(sph.at("B"), normal_a.at("B"), normal_b.at("B"));
		MX gamma = vertcat(sph.at("gamma"), normal_a.at("gamma"), normal_b.at("gamma"));

		return Function("universal",
			{ x },
			{ B, Phi, gamma },
			{ "x" },
			{ "B", "Phi", "gamma" }
		);
	}

	Function build_constraint(const Joint& joint)
	{
		switch (joint.type)
		{
		case Joint::spherical:
			return get_spherical_functor(joint);
		case Joint::universal:
			return get_universal_functor(joint);
		case Joint::revolute:
			return get_revolute_functor(joint);
		default:
			std::cerr << "Provided joint is not implemented." << std::endl;
			break;
		}
	}

	Function build_control(const Joint& j)
	{
		// Implementation of Joint's Functor control:
		// Moment introduced by the control at a joint j, given a system's state x 
		// and a joint control u
		
		MX x = MX::sym("x", 13 * j.seg_count, 1);
		MX u = MX::sym("u", j.dof, 1);
		MX g = MX(6 * j.seg_count, 1);
		MX m = MX(3, 1);

		// Implementation
		MX Ai = j.nodes.first.A(x);
		MX Aj = j.nodes.second.A(x);

		// Note: all "vecs" in a joint instance are unit vectors
		switch (j.type)
		{
		case Joint::revolute:
			m = u * mtimes(Ai, j.vecs.ni);
			break;
		case Joint::universal:
			m += u(0) * mtimes(Ai, j.vecs.ni);
			m += u(1) * mtimes(Aj, j.vecs.nj);
			break;
		case Joint::spherical:
			m = mtimes(Ai, u);
			break;
		default:
			std::cerr << "Joint wasn't recognized" << std::endl;
		}

		g(j.nodes.first.w_i_v()) = mtimes(Ai.T(), m);
		g(j.nodes.second.w_i_v()) = -mtimes(Aj.T(), m);
		return Function("joint_control",
			{ x, u },
			{ g, m },
			{ "x", "u" },
			{ "g_u", "m" }
		);
	}

	// Normalizes vecs in a map and returns them as a joint_vecs
	Joint::joint_vecs parse_joint_vecs(const vdict& raw_vecs)
	{
		Joint::joint_vecs parsed_vecs;

		for (auto const& entry : raw_vecs)
		{
			DM v = DM(entry.second) / norm_2(entry.second);
			if (entry.first == "ni")
				parsed_vecs.ni = v;
			else if (entry.first == "nj")
				parsed_vecs.nj = v;
		}

		return parsed_vecs;
	}

	// Implementation of (the only) Joint constructor
	Joint::Joint(const std::string& name,
		const Joint::joint_type& j_type,
		const std::pair<Node, Node>& nodes,
		const vdict& vecs,
		const int u_index) :
		dof(body::dof(j_type)),
		seg_count(nodes.first.seg_count),
		name(name),
		type(j_type),
		nodes(nodes.first, nodes.second),
		vecs(parse_joint_vecs(vecs)),
		u_slice(Slice(u_index, u_index + this->dof)),
		constraint(build_constraint(*this)),
		control(build_control(*this))
	{
	}

	MX Joint::control_ts(const MX& X, const MX& U) const
	{
		MX m = MX(3, U.size2());
		for (int col = 0; col < U.size2(); ++col)
		{
			MXDict in = { {"x", X(Slice(), col)}, {"u", U(this->u_slice, col)} };
			MXDict out = this->control(in);
			m(Slice(), col) = out.at("m");
		}
		
		return m;
	}
}