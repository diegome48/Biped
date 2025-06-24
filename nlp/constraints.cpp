#include "constraints.h"
#include "cost_functions.h"
#include "body/params.h"
#include "dynamics.h"
#include "helpers/direct_state_manipulation.h"
#include <cassert>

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

	std::vector<MX> quaternion_mod_constraints(const MXDict& all_vars,
		bool return_conditionals)
	{
		std::vector<MX> cons;

		for (int t = 0; t < par::N; ++t)
		{
			MX xt = all_vars.at("X")(Slice(), t);
			for (const body::Node& n : par::system.get_com_nodes())
				cons.push_back(sumsqr(n.p(xt)) - 1.0);
		}

		if (!return_conditionals) return cons;

		for (int i = 0; i < cons.size(); ++i)
			cons[i] = cons[i] == 0;
		return cons;
	}

	Function periodic_node_discrepancy()
	{
		// State at the time where periodicy is enforced
		MX X = MX::sym("X", par::x_dim, par::N);
		MX x0 = X(Slice(), 0);
		MX xN = X(Slice(), par::N-1);
		MX displacement = vertcat(MX(par::distance), MX(2, 1));

		auto node_count = par::system.periodic_nodes.size();
		MX error_vector = MX(node_count, 1);
		for (int i = 0; i < node_count; ++i)
		{
			const body::Node& n = par::system.periodic_nodes.at(i);
			MX rN = n.r(xN);
			MX target = n.r(x0)(0) + displacement;
			error_vector(i) = rN - target;
		}

		MX error_scalar = sumsqr(error_vector);

		return Function("periodic_nodes_error",
			{ X },
			{ error_vector, error_scalar },
			{ "xN" },
			{ "error_vector", "error_scalar" }
		);
	}

	MX com_displacement(const MXDict& all_vars, double distance, bool return_conditional)
	{
		MX com_i = par::system.com(all_vars.at("X")(Slice(), 0));
		MX com_f = par::system.com(all_vars.at("X")(Slice(), par::N-1));

		MX con = com_f(0) - com_i(0) - distance;
		if (return_conditional) con = con == 0;
		return con;
	}

	std::vector<MX> bounded_grf(const MXDict& all_vars)
	{
		std::vector<MX> cons;
		for (int t = 0; t < par::N; ++t)
		{
			MX xt = all_vars.at("X")(Slice(), t);
			MX grf = par::system.grf(xt);
			cons.push_back(sumsqr(grf) < par::max_grf * par::max_grf);
		}
		return cons;
	}

	std::vector<MX> general_bounds(const MXDict& all_vars)
	{
		std::vector<MX> bounds;
		for (body::Node& com_node : par::system.get_com_nodes())
		{
			MX rcom{ com_node.r(all_vars.at("X")) };
			bounds.push_back(Opti::bounded(par::rlb, rcom, par::rub));
		}

		if (all_vars.count("grf_vertical_offset"))
		{
			MX offset = all_vars.at("grf_vertical_offset");
			bounds.push_back(Opti::bounded(par::grf_offset_lb, offset, par::grf_offset_ub));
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

	Function build_model_vs_mocap_grf_error_functor(par::GrfTrack track, bool left, const MocapData& data)
	{
		assert(track != par::GrfTrack::nothing && "Cannot build GRF error while not tracking GRF.");
		bool vertical = track == par::GrfTrack::vertical;
		std::string components = vertical ? "vertical" : "vector";
		std::string side = left ? "left" : "right";
		std::string f_name = "model_vs_mocap_" + components + "_grf_diff_" + side + "_side";
		
		MX X = MX::sym("X", par::x_dim, par::N);
		MX errors = MX(par::N, 1);

		for (int t = 0; t < par::N; ++t)
		{
			DM mocap = DM(data.grf.at(side).at(t));
			MX model = par::system.grf_side(X(Slice(), t), left);
			errors(t) = sumsqr(vertical ? mocap(1) - model(1) : mocap - model);
		}

		return Function(f_name,
			{ X },
			{ errors },
			{ "X" },
			{ "errors" }
		);
	}

	Function build_model_vs_mocap_grf_error_functor(par::GrfTrack track, const MocapData& data)
	{
		assert(track != par::GrfTrack::nothing && "Cannot build GRF error while not tracking GRF.");
		bool vertical = track == par::GrfTrack::vertical;
		std::string components = vertical ? "vertical" : "vector";
		std::string f_name = "model_vs_mocap_" + components + "_grf_diff";

		MX X = MX::sym("X", par::x_dim, par::N);
		MX errors = MX(par::N, 1);

		DM all_mocap_grf = DM(data.grf.at("left")) + DM(data.grf.at("right"));
		for (int t = 0; t < par::N; ++t)
		{
			DM mocap = all_mocap_grf(Slice(), t);
			MX model = par::system.grf(X(Slice(), t));
			errors(t) = sumsqr(vertical ? mocap(1) - model(1) : mocap - model);
		}

		return Function(f_name,
			{ X },
			{ errors },
			{ "X" },
			{ "errors" }
		);
	}

	std::vector<MX> track_grf(const MXDict& all_vars,
		par::GrfTrack grf_track,
		double max_error,
		const MocapData& data)
	{
		std::vector<MX> errors;
		if (par::split_grf)
		{
			for (bool left : {true, false})
			{
				Function error_functor = build_model_vs_mocap_grf_error_functor(grf_track, left, data);
				MXDict out = error_functor({ {"X", all_vars.at("X")} });
				errors.push_back(out.at("errors"));
			}
		}
		else
		{
			Function error_functor = build_model_vs_mocap_grf_error_functor(grf_track, data);
			MXDict out = error_functor({ {"X", all_vars.at("X")} });
			errors.push_back(out.at("errors"));
		}

		if (max_error <= 0.0)
			return errors;

		for (int i = 0; i < errors.size(); ++i)
			errors[i] = (errors[i] <= max_error * max_error);

		return errors;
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

	std::vector<MX> zero_velocity(const MXDict& all_vars, bool return_conditionals)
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