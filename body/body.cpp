#include "body.h"
#include "settings.h"
#include "helpers/io.h"
#include "helpers/linalg.h"

#include <set>

namespace body
{
	std::vector<Function> get_all_functors(const jdict& joints)
	{
		std::vector<Function> functors;
		for (const auto& dict_pair : joints)
			functors.push_back(dict_pair.second.constraint);
		return functors;
	}

	Function build_Phi(const std::vector<Function>& all_functors, int x_dim)
	{
		MX x = MX::sym("x", x_dim, 1);

		std::vector<MX> split_Phi;
		for (const Function& F : all_functors)
			split_Phi.push_back(F({ {"x", x} }).at("Phi"));
		
		return Function("Phi",
			{ x },
			{ vertcat(split_Phi) },
			{ "x" },
			{ "Phi" }
		);
	}

	Function build_B(const std::vector<Function>& all_functors, int x_dim)
	{
		MX x = MX::sym("x", x_dim, 1);

		std::vector<MX> split_B;
		for (const Function& F : all_functors)
			split_B.push_back(F({ {"x", x} }).at("B"));

		return Function("B",
			{ x },
			{ vertcat(split_B)},
			{ "x" },
			{ "B" }
		);
	}

	Function build_gamma(const std::vector<Function>& all_functors, int x_dim)
	{
		MX x = MX::sym("x", x_dim, 1);

		std::vector<MX> split_gamma(all_functors.size());

		for (const Function& F : all_functors)
			split_gamma.push_back(F({ {"x", x} }).at("gamma"));

		return Function("gamma",
			{ x },
			{ vertcat(split_gamma) },
			{ "x" },
			{ "gamma" }
		);
	}


	

	/*
		IMPLEMENTATION OF BODY
	*/

	int get_u_dim(const jdict& joints)
	{
		int u_dim = 0;
		for (const auto& j_pair : joints)
			u_dim += j_pair.second.dof;
		return u_dim;
	}

	MX Body::g_u(const MX& x, const MX& u) const
	{
		MX g = MX(6 * this->seg_count, 1);
	
		int u_index = 0;
		for (const auto& j_pair : this->joints)
		{
			const Joint& j = j_pair.second;
			MX joint_u = u(Slice(u_index, u_index + j.dof));
			MXDict out = j.control({ { "x", x }, { "u", joint_u } });
			g += out.at("g_u");
			u_index += j.dof;
		}
	
		return g;
	}

	MX Body::grf(const MX& x) const
	{
		MX g = MX(6 * this->seg_count, 1);
		for (const Node& n : this->grf_nodes)
			g(n.v_i_v()) += n.grf(x, this->grf_vertical_offset);
		return g;
	}

	MX Body::grf_side(const MX& x, bool left) const
	{
		char prefix = left ? 'l' : 'r';
		nodeview nodes{};
		for (const Node& n : this->grf_nodes)
			if (n.name.at(0) == prefix)
				nodes.push_back(n);

		MX g{ 3, 1 };
		for (const Node& n : nodes)
			g += n.grf(x, this->grf_vertical_offset)(Slice(0, 3));

		return g;
	}

	MX Body::residuals(const MX& x) const
	{
		MX g_res = MX(6 * this->seg_count, 1);
		for (int i = 0; i < this->residual_nodes.size(); ++i)
		{
			MX res_node = x(Slice(i, i + 6));
			Slice g_node_i = this->residual_nodes.at(i).get().v_i_v();
			g_res(g_node_i) = res_node;
		}

		return g_res;
	}

	nodeview node_selection(const sdict& segs, const nodelocs& selection)
	{
		nodeview ns;
		for (const auto& n_loc : selection)
		{
			std::string seg_name = n_loc.first;
			std::string node_name = seg_name + "_" + n_loc.second;
			ns.push_back(segs.at(seg_name).get_node(node_name));
		}
		return ns;
	}

	Function build_app_forces(const Body& body)
	{
		MX x = MX::sym("x", body.seg_count * 13, 1);
		MX u = MX::sym("u", body.u_dim, 1);
		MX r = MX::sym("r", body.res_dim, 1);
		MX g = body.g_u(x, u) +
			body.gravity_force +
			body.grf(x) +
			body.residuals(r);
		
		return Function("g",
			{x, u, r},
			{ g },
			{"x", "u", "r"},
			{ "g" }
		);
	}

	Function build_acceleration(const Body& body)
	{
		// Input definition
		MX g = MX::sym("g", 6 * body.seg_count);
		MX b = MX::sym("b", 6 * body.seg_count);
		MX B = MX::sym("B", body.constraint_count, 6 * body.seg_count);
		MX l = MX::sym("l", body.constraint_count);

		// Solve linear equation problem M*vdot = f
		MX vdot = mtimes(
			body.get_inv_mass_matrix(),
			g - b + mtimes(B.T(), l)
		);

		return Function("accelerations",
			{ g, b, l, B },
			{ vdot },
			{ "g", "b", "l", "B" },
			{ "vdot" });
	}

	Body::Body(const body_input& in):
		segments(in.segments),
		joints(in.joints),
		periodic_nodes(node_selection(this->segments, in.periodic_nodes)),
		grf_nodes(node_selection(this->segments, in.grf_nodes)),
		seg_count(static_cast<int>(this->segments.size())),
		residual_nodes(node_selection(this->segments, in.residual_nodes)),
		split_grf(in.split_grf)
	{
		// Constraint-related
		std::vector<Function> joint_functors = get_all_functors(joints);
		this->Phi = build_Phi(joint_functors, 13*this->seg_count);
		this->B = build_B(joint_functors, 13 * this->seg_count);
		this->gamma = build_gamma(joint_functors, 13 * this->seg_count);

		this->constraint_count = this->Phi.size1_out("Phi");
		this->u_dim = get_u_dim(this->joints);
		this->res_dim = 6 * static_cast<int>(this->residual_nodes.size());

		// Gravity force
		this->gravity_force = mtimes(this->get_mass_matrix(), 
			repmat(DM({ 0, -9.81, 0, 0, 0, 0 }), this->seg_count, 1));

		this->app_forces = build_app_forces(*this);
		this->acceleration_functor = build_acceleration(*this);
	}

	nodeview Body::get_all_nodes() const
	{
		nodeview ns;
		for (const auto& s : this->segments)
			for (const auto& n_name : s.second.get_node_names())
				ns.push_back(s.second.get_node(n_name));
		return ns;
	}

	double Body::get_mass() const
	{
		double mass = 0;
		for (const auto& s : this->segments)
			mass += s.second.mass;
		return mass;
	}

	DM Body::get_mass_matrix() const
	{
		std::vector<DM> all_masses = {};
		for (const auto& sp : this->segments)
			all_masses.push_back( diag(sp.second.get_mass_matrix()) );

		return diag(vertcat(all_masses));
	}

	DM Body::get_inv_mass_matrix() const
	{
		std::vector<DM> all_inv_masses = {};
		for (const auto& sp : this->segments)
			all_inv_masses.push_back(diag(sp.second.get_inv_mass_matrix()));

		return diag(vertcat(all_inv_masses));
	}
	
	const DM Body::get_initial_state() const
	{
		DM x0 = DM(13 * this->seg_count, 1);
		int i = 0;
		for (const auto& sp : this->segments)
		{
			// Setting positions
			int qi = 7 * i;		// segment's q index
			x0(Slice(qi, qi + 7)) = sp.second.get_q0();
			x0(qi + 1) += 0.01;

			// Setting velocities
			int vi = 7 * this->seg_count + 6 * i; // segment's v index
			x0(Slice(vi, vi + 6)) = sp.second.get_v0();
			x0(vi) += 1.0;
			x0(vi+2) += 1.0;
			
			++i;
		}

		return x0;
	}

	const Node& Body::get_node(const std::string& seg_node) const
	{
		size_t pos = seg_node.find("_");
		std::string s = seg_node.substr(0, pos);
		return this->segments.at(s).get_node(seg_node);
	}

	const Node* Body::find_node(const std::string& node_name) const
	{
		const static nodeview all_nodes{ this->get_all_nodes() };
		for (const Node& n : all_nodes)
		{
			bool ending_matches = node_name.size() > n.name.size() ?
				false : 
				std::equal(node_name.rbegin(), node_name.rend(), n.name.rbegin());
			if (ending_matches)
				return &n;
		}
		return nullptr;
		
	}

	double Body::minimum_height(const DM& X) const
	{
		double y_min = DBL_MAX;
		for (const auto& n : this->get_all_nodes())
		{
			for (int t = 0; t < X.size2(); ++t)
			{
				DM xt = X(Slice(), t);
				double y = evalf(n.get().r(xt)(2)).scalar();
				if (y < y_min)
					y_min = y;
			}
		}
		return y_min;
	}

	MX Body::com(const MX& X) const
	{
		double M{ 0 };
		MX r_com = MX(3, X.size2());

		for (const auto& s : this->segments)
		{
			double m = s.second.mass;
			std::string n_name = s.second.get_name() + "_com";
			M += m;
			r_com += m * s.second.get_com().r(X);
		}

		return r_com / M;
	}

	MX Body::com_v(const MX& X) const
	{
		double M{ 0 };
		MX rdot_com = MX(3, X.size2());

		for (const auto& s : this->segments)
		{
			double m = s.second.mass;
			std::string n_name = s.second.get_name() + "_com";
			M += m;
			rdot_com += m * evalf(s.second.get_node(n_name).rdot(X));
		}

		return rdot_com / M;
	}

	MX Body::rfoot(const MX& X) const
	{
		assert(this->contains_node("rfoot_com"));
		return this->get_node("rfoot_com").r(X);
	}

	MX Body::lfoot(const MX& X) const
	{
		assert(this->contains_node("lfoot_com"));
		return this->get_node("lfoot_com").r(X);
	}

	bool Body::contains_node(const std::string& seg_node) const
	{
		try
		{
			this->get_node(seg_node);
		}
		catch (const std::exception&)
		{
			return false;
		}
		return true;
	}

	void Body::adjust_grf(DM& X, double max_grf) const
	{
		const static Slice y_ids = Slice(1, 7*this->seg_count, 7);
		int N = X.size2();
		double penetration_goal = - max_grf / par::grf::k;
		
		double min_height = INFINITY;
		for (const auto& node : this->grf_nodes)
		{
			for (int t = 0; t < N; ++t)
			{
				DM xt = X(Slice(), t);
				double y = evalf(node.get().r(xt)(1)).scalar();
				if (y < min_height) min_height = y;
			}
		}
		double lift = penetration_goal - min_height;
		X(y_ids, Slice()) += lift;
	}
	
	bool Body::initial_state_feasibility(double tol, bool print_on_fail) const
	{
		
		DMDict Phi_in = { { "x", this->get_initial_state() } };
		DMDict Phi_out = this->Phi(Phi_in);
		
		DM cons = Phi_out.at("Phi");
		double norm = norm_2(cons).scalar();
		bool feasible = norm < tol;

		if (!feasible && print_on_fail)
			this->report_joint_violation(Phi_in.at("x"), tol);
		
		return feasible;
	}

	void Body::report_joint_violation(DM& x, double tol) const
	{
		DMDict input = { {"x", x}};
		std::cout << "\nJoint violation report:\n----------------------\n";
		for (const auto& j_pair : this->joints)
		{
			std::string name = j_pair.first;
			Joint j = j_pair.second;
			DMDict out = j.constraint(input);
			DM phi = out.at("Phi");
			double norm = norm_2(phi).scalar();

			if (norm < tol)
				continue;
			std::cout << "\n" << name << std::endl;
			std::cout << "----------\nPhi vector:\n";
			std::cout << phi << std::endl;
		}
	}

	// Singleton-type access
	const Body& Body::access(const std::string& filename)
	{
		const static Body instance{io::read_body(filename)};
		return instance;
	}
}