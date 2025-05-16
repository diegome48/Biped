#include "constraints.h"
#include "cost_functions.h"
#include "body/params.h"
#include "dynamics.h"

namespace nlp
{
	MXDict extract_input(int i, const MXDict& vars, const Function& rule)
	{

		MXDict in {
			{"xa", vars.at("X")(Slice(), i)},
			{"ua", vars.at("U")(Slice(), i)},
			{"la", vars.at("L")(Slice(), i)},
			{"ra", vars.at("R")(Slice(), i)},
			{"xb", vars.at("X")(Slice(), i+1)}
		};

		if (rule.name() == "euler_forward")
			return in;

		if (rule.name() == "euler_midpoint" || rule.name() == "hermite_simpson")
		{
			in["ub"] = vars.at("U")(Slice(), i + 1);
			in["lb"] = vars.at("L")(Slice(), i + 1);
			in["rb"] = vars.at("R")(Slice(), i + 1);
			return in;
		}

		throw std::exception("Rule's name wasn't recognized");
	}

	std::vector<MX> dynamic_constraints(const MXDict& all_vars,
		bool return_conditionals)
	{
		std::vector<MX> cons;
		const static double norm = 1.0 / par::N / par::x_dim;

		Function rule = dyn::get_dynamic_rule();
		MXDict in;
		// For the N-2 first intervals we use the chosen dynamic rule
		for (int i = 0; i < par::N - 2; ++i)
		{
			in = extract_input(i, all_vars, rule);
			cons.push_back(rule(in).at(par::e_type) * norm);
		}

		// We constraint the last interval (between N-2, N-1)
		Function rule_last = dyn::get_dynamic_rule(true);
		in = extract_input(par::N - 2, all_vars, rule_last);
		cons.push_back(rule_last(in).at(par::e_type) * norm);

		if (return_conditionals)
			for (int i = 0; i < cons.size(); ++i)
				cons[i] = (cons[i] == 0);

		return cons;
	}

	std::vector<DM> dynamic_constraints(const DMDict& all_vars,
		bool return_conditionals)
	{
		MXDict mx_vars{};
		for (const auto& k_v : all_vars)
			mx_vars[k_v.first] = k_v.second;

		std::vector<DM> cons;
		for (const MX& x : dynamic_constraints(mx_vars, return_conditionals))
			cons.push_back(evalf(x));
		return cons;
	}

	std::vector<MX> initial_state(const MXDict& all_vars, const DM& x0, bool return_conditionals)
	{
		MX con = x0 - all_vars.at("X")(Slice(), 0);
		if (return_conditionals)
			con = con == 0;
		return { con };
	}

	std::vector<MX> joint_constraints(const MXDict& all_vars,
		bool include_first,
		bool return_conditionals)
	{
		if (par::l_dim == 0)
			return {};

		 const static double norm = 1.0/par::x_dim;
		 int t0 = include_first ? 0 : 1;

		MXVector cons = {};
		for (int t = t0; t < par::N; ++t)
		{
			MXDict input{ {"x", all_vars.at("X")(Slice(), t)} };
			for (const auto& j_item : par::system.get_joints())
			{
				MXDict output = j_item.second.constraint(input);
				cons.push_back(norm * sumsqr(output.at("Phi")));
			}
		}
		
		if (return_conditionals)
			for (int i = 0; i < cons.size(); ++i)
				cons[i] = (cons[i] == 0);

		return cons;
	}

	MX differential_velocity(const MX& X, bool add_padding=true)
	{
		MX V{ par::v_dim, par::N + add_padding - 1};
		for (int t = 0; t < par::N-1; ++t)
		{
			MX qa = X(Slice(0, par::q_dim), t);
			MX qb = X(Slice(0, par::q_dim), t+1);
			MX qdot = (qb - qa) / par::h;
			V(Slice(), t) = alg::qdot_to_v(qa, qdot);
		}
		
		if (add_padding)
		{
			V(Slice(), par::N - 1) = V(Slice(), par::N - 2);
		}

		return V;
	}

	DM differential_velocity(const DM& X, bool add_padding = true)
	{
		return evalf(differential_velocity(MX(X), add_padding));
	}

	void make_velocity_consistent(DM& X)
	{
		const static Slice vi = Slice(par::q_dim, par::x_dim);
		X(vi, Slice()) = differential_velocity(X, true);
	}

	void make_grf_consistent(DM& X, const DM& R)
	{
		for (int t = 0; t < par::N-1; ++t)
		{
			double pen = R(1, t).scalar() / par::grf::k;
			for (int i = 0; i < par::system.seg_count; ++i)
				X(7*i + 1, t) -= pen;
		}
		double pen = R(1, par::N - 2).scalar() / par::grf::k;
		for (int i = 0; i < par::system.seg_count; ++i)
			X(7 * i + 1, par::N-1) -= pen;
	}

	std::vector<MX> quaternion_mod_constraints(const MXDict& all_vars,
		bool return_conditionals)
	{
		std::vector<MX> cons;

		for (int t = 0; t < par::N; ++t)
		{
			MX xt = all_vars.at("X")(Slice(), t);
			for (const auto& s : par::system.get_all_segments())
			{
				const MX p = s.second.get_com().p(xt);
				cons.push_back(sumsqr(p) - 1.0);
			}
		}

		if (!return_conditionals) return cons;

		for (int i = 0; i < cons.size(); ++i)
			cons[i] = cons[i] == 0;
		return cons;
	}

	Function initial_discrepancy()
	{
		MX x0 = MX::sym("x0", par::x_dim, 1);
		MX error_vector = x0 - par::x0;
		MX error_scalar = sumsqr(error_vector);

		return Function("initial_state_error",
			{ x0 },
			{ error_vector, error_scalar },
			{ "x0" },
			{ "error_vector", "error_scalar" }
		);
	}

	Function periodic_node_discrepancy()
	{
		// State at the time where periodicy is enforced
		MX xN = MX::sym("xN", par::x_dim, 1);

		auto node_count = par::system.periodic_nodes.size();
		MX error_vector = MX(node_count, 1);
		for (int i = 0; i < node_count; ++i)
		{
			const body::Node& n = par::system.periodic_nodes.at(i);
			MX var = n.r(xN)(0);
			MX target = n.r(par::x0)(0) + par::distance;

			error_vector(i) = var - target;
		}

		MX error_scalar = sumsqr(error_vector);

		return Function("periodic_nodes_error",
			{ xN },
			{ error_vector, error_scalar },
			{ "xN" },
			{ "error_vector", "error_scalar" }
		);
	}

	std::vector<MX> task_constraints(const MXDict& all_vars,
		bool return_conditionals)
	{
		if (par::u_dim == 0)
			return {};

		MX x0 = all_vars.at("X")(Slice(), 0);
		MX xN = all_vars.at("X")(Slice(), par::N - 1);

		// Fix initial position
		MX g_x0 = initial_discrepancy()({ {"x0", x0} }).at(par::e_type);
		if (return_conditionals)
			g_x0 = (g_x0 == 0);
		if (par::system.periodic_nodes.size() == 0)
			return { g_x0 };
		
		return { g_x0 };
	}

	MX com_displacement(const MXDict& all_vars, double distance, bool return_conditional)
	{
		MX com_i = par::system.com(all_vars.at("X")(Slice(), 0));
		MX com_f = par::system.com(all_vars.at("X")(Slice(), par::N-1));

		MX con = com_f(0) - com_i(0) - distance;
		if (return_conditional) con = con == 0;
		return con;
	}

	std::vector<MX> limit_grf(const MXDict& all_vars)
	{
		std::vector<MX> cons;
		for (int t = 0; t < par::N; ++t)
		{
			MX xt = all_vars.at("X")(Slice(), t);
			MX vertical_grf = par::system.grf(xt)(1);
			cons.push_back(vertical_grf < par::max_grf);
		}
		return cons;
	}

	std::vector<MX> general_bounds(const MXDict& all_vars)
	{
		std::vector<MX> bounds = {};
		for (int t = 1; t < par::N; ++t)
		{
			MX xt = all_vars.at("X")(Slice(), t);
			for (const auto& s : par::system.get_all_segments())
			{
				MX rcom{ s.second.get_com().r(xt) };
				bounds.push_back(Opti::bounded(par::rlb, rcom, par::rub));
			}
		}

		if (!all_vars.count("U"))
			return bounds;

		for (int t = 0; t < par::N - 1; ++t)
		{
			MX ut = all_vars.at("U")(Slice(), t);
			bounds.push_back(Opti::bounded(par::ulb, ut, par::uub));
		}

		return bounds;
	}
	std::vector<MX> on_top(const MXDict& all_vars, const body::Node& top, const body::Node& bottom, Slice range)
	{
		std::vector<MX> cons;
		for (int t : range.all())
		{
			MX y_top{ top.r(all_vars.at("X")(Slice(), t))(1)};
			MX y_bottom{ bottom.r(all_vars.at("X")(Slice(), t))(1)};
			cons.push_back(y_top > y_bottom);
		}
		return cons;
	}

	Function build_grf_error(const matrix_dict& data, bool only_vertical)
	{
		MX X = MX::sym("X", par::x_dim, par::N);
		MX error = MX(2 * par::N, 1);

		for (int i = 0; i < par::N; ++i)
		{
			MX xt = X(Slice(), i);
			for (bool left : {false, true})
			{
				DM mocap = DM(data.at(left ? "left" : "right").at(i));
				MX state = par::system.grf_side(xt, left);
				error(2 * i + left) = only_vertical ?
					sumsqr(mocap(1) - state(1)) :
					sumsqr(mocap - state);
			}
		}

		return Function("grf_tracker",
			{ X },
			{ error },
			{ "X" },
			{ "error" }
		);
	}

	std::vector<MX> track_grf(const MXDict& all_vars,
		const matrix_dict& data,
		bool only_vertical,
		bool return_conditional)
	{
		Function tracker{ build_grf_error(data, only_vertical) };
		MX error { tracker({{"X", all_vars.at("X")}}).at("error") };
		std::vector<MX> v;
		v.push_back(
			return_conditional?
			error == 0 :
			error
		);
		return v;
	}

	std::vector<MX> consistent_velocity(const MXDict& all_vars, bool return_conditionals)
	{
		std::vector<MX> cons;

		MX V_state = all_vars.at("X")(Slice(par::q_dim, par::x_dim), Slice());
		MX V_diff = differential_velocity(all_vars.at("X"), true);
		for (int t = 0; t < par::N; ++t)
		{
			MX vt_state = V_state(Slice(), t);
			MX vt_diff = V_diff(Slice(), t);
			cons.push_back(sumsqr(vt_state - vt_diff));
		}


		if (!return_conditionals)
			return cons;
		
		for (int i = 0; i < cons.size(); ++i)
			cons[i] = (cons[i] == 0);
		return cons;
	}

	std::vector<MX> zero_velocity(const MXDict& all_vars, bool return_conditionals = true)
	{
		const static Slice vi = Slice(par::q_dim, par::x_dim);
		std::vector<MX> cons;
		for (int t = 0; t < par::N; ++t)
		{
			MX vt = all_vars.at("X")(vi, t);
			cons.push_back(sumsqr(vt));
		}

		if (!return_conditionals)
			return cons;

		for (int i = 0; i < cons.size(); ++i)
		{
			cons[i] = (cons[i] == 0);
		}
		return cons;
	}
}