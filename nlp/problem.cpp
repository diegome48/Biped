#include "problem.h"
#include "helpers/integrator.h"
#include "helpers/linalg.h"
#include "body/body.h"
#include "body/params.h"
#include "dynamics.h"
#include "constraints.h"
#include "cost_functions.h"

namespace nlp
{
	const static std::map<problem_status, std::string> status_description
	{
		{ not_started, "Problem's solve hasn't been called yet" },
		{ failed, "There was an error finding the solution" },
		{ solution_found, "A solution has been found" },
	};
	
	InverseKinematics::InverseKinematics(bool track_velocity, const MocapData& mocap_data)
	{
		this->problem_name = "Inverse Kinematics";
		this->vars = { {"X", this->opti.variable(par::x_dim, par::N)} };
		MX cost = nlp::marker_tracking_error(vars, mocap_data);

		this->opti.minimize(cost);
		this->opti.subject_to(nlp::joint_constraints(this->vars));
		this->opti.subject_to(nlp::quaternion_mod_constraints(this->vars));
		if (track_velocity)
			this->opti.subject_to(nlp::consistent_velocity(this->vars));
		else
			this->opti.subject_to(nlp::zero_velocity(this->vars));
		
		this->set_initial_guess(par::linear_guess);
	}

	ForwardDynamics::ForwardDynamics()
		: ForwardDynamics(par::U_guess, par::x0) {}

	ForwardDynamics::ForwardDynamics(const DM& U, const DM& x0)
	{
		this->problem_name = "Forward Dynamics";
		this->vars = {
			{"X", opti.variable(par::x_dim, par::N)},
			{"U", U},
			{"L", opti.variable(par::l_dim, par::N - 1)},
			{"R", MX(par::r_dim, par::N - 1)}
		};

		this->opti.minimize(1);
		this->opti.subject_to(nlp::dynamic_constraints(this->vars));
		this->opti.subject_to(nlp::initial_state(this->vars, x0));
		this->opti.subject_to(nlp::joint_constraints(this->vars));
		this->set_initial_guess(par::linear_guess);
	}

	InverseDynamics::InverseDynamics(const DM& X)
	{
		this->problem_name = "Inverse Dynamics";
		this->vars = {
			{"X", X},
			{"U", opti.variable(par::u_dim, par::N - 1)},
			{"L", opti.variable(par::l_dim, par::N - 1)},
			{"R", opti.variable(par::r_dim, par::N - 1)}
		};

		MX cost = sumsqr(vertcat(nlp::dynamic_constraints(this->vars, false)));

		this->opti.minimize(cost);
		this->opti.subject_to(nlp::general_bounds(this->vars));
		this->opti.subject_to(nlp::bounded_grf(this->vars));
		this->set_initial_guess(par::linear_guess);
	}
	
	OptimalControl::OptimalControl(const DMDict& guess)
	{
		this->problem_name = "Optimal Control";
		this->vars = {
			{"X", opti.variable(par::x_dim, par::N)},
			{"U", opti.variable(par::u_dim, par::N - 1)},
			{"L", opti.variable(par::l_dim, par::N - 1)},
			{"R", MX(par::r_dim, par::N - 1)}
		};

		const body::Node& heel_com = par::system.get_node("heel_com");
		const body::Node& shank_com = par::system.get_node("shank_com");
		const body::Node& thigh_com = par::system.get_node("thigh_com");
		this->opti.minimize(1);
		this->opti.subject_to(nlp::initial_state(this->vars, guess));
		this->opti.subject_to(nlp::dynamic_constraints(this->vars));
		this->opti.subject_to(nlp::joint_constraints(this->vars));
		this->opti.subject_to(nlp::general_bounds(this->vars));
		this->opti.subject_to(nlp::bounded_grf(this->vars));
		this->opti.subject_to(nlp::on_top(this->vars, thigh_com, shank_com));
		this->opti.subject_to(nlp::on_top(this->vars, shank_com, heel_com));
		this->set_initial_guess(guess);
	}

	std::vector<std::string> Problem::var_names()
	{
		std::vector<std::string> names;
		for (const auto& k_v : this->vars)
			names.push_back(k_v.first);
		return names;
	}

	DMDict Problem::extract_vars()
	{
		DMDict vars;
		for (auto& n : this->var_names())
			vars[n] = this->value(n);
		return vars;
	}

	void Problem::solve(bool save_vars, std::ostream& out)
	{
		out << "Solving problem (" << this->problem_name << ")\n";

		try
		{
			this->opti.solve();
			this->status = problem_status::solution_found;
		}
		catch (const std::exception& ex)
		{
			this->error_msg = ex.what();
			this->status = problem_status::failed;
			out << "An exception ocurred while solving the problem:\n";
			out << ex.what() << std::endl;
		}

		out << "Finished attempting to solve problem (";
		out << this->problem_name << ").\n";
		this->report_status(out);
		// If offset had been set as symbolic during problem, it is set to the last numerical value.
		MX offset = par::system.get_vertical_offset();
		if (offset.is_symbolic())
			par::system.set_vertical_offset(this->value(offset));
		if (save_vars)
			this->save_vars();
	}

	void Problem::save_vars()
	{
		std::cout << "Saving variables...\n";
		DMDict solution = this->extract_vars();
		for (std::string& var : this->var_names())
		{
			if (var == "grf_vertical_offset")
				continue;
			solution[var].to_file(par::dirs.at(var));
		}
		this->report.load_data(solution).dump(par::dirs.at("report"));
		std::cout << "Variables saved.\n" << std::endl;
	}

	void Problem::set_initial_guess(const DMDict& guess)
	{
		for (const auto& v : this->var_names())
		{
			bool not_symbolic = !this->vars.at(v).is_symbolic();
			bool not_in_guess = guess.find(v) == guess.end();
			if (not_symbolic || not_in_guess)
				continue;
			this->opti.set_initial(this->vars.at(v), guess.at(v));
		}
	}

	DM Problem::get_constraint_history()
	{
		DM X = this->value("X");
		DM Phi = DM(par::l_dim, X.size2());

		for (int t = 0; t < X.size2(); ++t)
		{
			DMDict in = { {"x", X(Slice(0, par::x_dim), t)}};
			Phi(Slice(), t) = par::system.Phi(in).at("Phi");
		}

		return Phi;
	}

	void Problem::report_status(std::ostream& out)
	{
		std::string description = status_description.at(this->status);
		out << "Status: " << description << std::endl;
		if (this->status != problem_status::failed) return;
		out << "Error message:\n" << this->error_msg << std::endl;
	}

	// Copies file located in input "in" into location specified in "out"
	void copy_file(const std::string& in, const std::string& out)
	{
		std::ifstream src(in);
		std::ofstream dst(out);

		dst << src.rdbuf();

		src.close();
		dst.close();
	}

	DM compute_grf(const DM& X)
	{
		DM grf = DM(3, par::N);

		for (int t = 0; t < par::N; ++t)
			for (const body::Node& n : par::system.grf_nodes)
				grf(Slice(), t) += evalf(n.grf(X(Slice(), t))(Slice(0, 3)));

		return grf;
	}

	void Problem::save_problem_vars()
	{
		DMDict num_vars{ this->extract_vars() };
		DM dyn_error = vertcat(dynamic_constraints(num_vars, false));

		num_vars.at("X").to_file(par::dirs.at("X"), "txt");
		num_vars.at("U").to_file(par::dirs.at("U"), "txt");
		dyn_error.to_file(par::dirs.at("dyn_error"), "txt");
		if (par::l_dim > 0)
		{
			num_vars.at("L").to_file(par::dirs.at("L"), "txt");
			this->get_constraint_history().to_file(par::dirs.at("con"), "txt");
		}
		if (par::system.grf_nodes.size() != 0)
			compute_grf(num_vars.at("X")).to_file(par::dirs.at("grf"), "txt");
	}

	void Problem::report_constraints(std::ostream& out)
	{
		MX X = this->vars.at("X");
		MX g = this->opti.g();

		out << "Elements of g:\n";
		for (int n = 0; n < g.size1(); ++n)
		{
			out << "Constraint number " << n << "\n";
			out << "Constrain expression:\n" << g(n) << "\n\n";
		}
	}

	void Problem::report_constraint_derivatives(std::ostream& out)
	{
		MX X = this->vars.at("X");
		MX g = this->opti.g();
		
		out << "Elements of g:\n";
		for (int n = 0; n < g.size1(); ++n)
		{
			MX jg = jacobian(g(n), X);
			
			out << "Constraint number " << n << "\n";
			out << "Jacobian expression:\n" << jg << "\n\n";
			if (this->status != problem_status::not_started)
				out << "Jacobian value:\n" << this->opti.value(jg) << "\n\n";
		}
	}

	MocapDataTracker::MocapDataTracker(const TrackerFlags& flags, const DMDict& guess, const MocapData& data, double max_grf_error)
	{
		assert(!(flags.track_grf_vector && flags.track_grf_vertical) && "Must either track vertical GRF, the complete vector GRF, or neither.");
		this->problem_name = "Mocap data tracker";
		this->vars = MXDict{ {"X", opti.variable(par::x_dim, par::N)} };
		if (flags.dynamic)
		{
			this->vars["U"] = opti.variable(par::u_dim, par::N-1);
			this->vars["L"] = opti.variable(par::l_dim, par::N-1);
			this->vars["R"] = opti.variable(par::r_dim, par::N-1);
		}
		if (flags.use_grf_offset)
		{
			this->vars["grf_vertical_offset"] = opti.variable(1, 1);
			par::system.set_vertical_offset(this->vars["grf_vertical_offset"]);
		}

		MX cost{ nlp::marker_tracking_error(this->vars, data)};
		this->opti.minimize(cost);

		this->opti.subject_to(nlp::joint_constraints(this->vars));
		this->opti.subject_to(nlp::general_bounds(this->vars));
		if (flags.dynamic)
			this->opti.subject_to(nlp::dynamic_constraints(this->vars));
		else
			this->opti.subject_to(nlp::quaternion_mod_constraints(this->vars));

		if (flags.track_grf_vector || flags.track_grf_vertical)
			this->opti.subject_to(nlp::track_grf(this->vars, flags.track_grf_vertical, flags.max_grf_error));
		else
			this->opti.subject_to(bounded_grf(this->vars));

		this->set_initial_guess(guess);
	}
	
	VerticalOffsetOptimization::VerticalOffsetOptimization(const DM& X, const MocapData& data, bool use_only_vertical_grf)
	{
		this->problem_name = "Vertical offset optimization";
		this->vars = MXDict{ 
			{"X", X },
			{"grf_vertical_offset", this->opti.variable(1, 1)}
		};
		par::system.set_vertical_offset(this->vars.at("grf_vertical_offset"));
		DM mocap_grf_left = DM(data.grf.at("left")).T();
		DM mocap_grf_right = DM(data.grf.at("right")).T();
		
		MX cost = grf_tracking_error(this->vars, data.grf, use_only_vertical_grf);
		for (int t = 0; t < X.size2(); ++t)
		{
			MX xt = MX(X(Slice(), t));
			for (bool left : {false, true})
			{
				MX model_grf = par::system.grf_side(xt, left);
				DM mocap_grf = left ? mocap_grf_left(Slice(), t) : mocap_grf_right(Slice(), t);
				cost + sumsqr(mocap_grf - model_grf);
			}
		}
		this->opti.minimize(cost);
	}
}