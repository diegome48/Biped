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
	static const body::Body& system = par::system;
	
	const static std::map<problem_status, std::string> status_description
	{
		{ not_started, "Problem's solve hasn't been called yet" },
		{ failed, "There was an error finding the solution" },
		{ solution_found, "A solution has been found" },
	};
	
	ComTracker::ComTracker(const io::matrix_dict& X_markers)
	{
		this->problem_name = "Center of mass tracker";
		this->vars = { {"X", this->opti.variable(par::x_dim, par::N)} };
		MX cost = nlp::marker_tracking_error(vars.at("X"), X_markers);

		this->opti.minimize(cost);
		this->opti.subject_to(nlp::joint_constraints(this->vars));
		this->opti.subject_to(nlp::quaternion_mod_constraints(this->vars));

		// TODO remove after being done with pixar
		int grf_node_count = static_cast<int>(par::system.grf_nodes.size());
		double mass = par::system.get_mass();
		double penetration = -mass * 9.81 / (grf_node_count * par::grf::k);
		for (const auto& n : par::system.grf_nodes)
		{
			for (int t = 0; t < par::N; ++t)
			{
				MX xt = this->vars.at("X")(Slice(), t);
				MX n_height = n.get().r(xt)(1);
				this->opti.subject_to(n_height > penetration);
			}
		}


		this->set_initial_guess(par::linear_guess);
	}

	ComTracker::ComTracker(const std::string& X_track_file) :
		ComTracker(io::read_matrix_dict(X_track_file))
	{}

	HeightTracker::HeightTracker(const vdict& marker_height)
	{
		this->problem_name = "Height tracker";
		this->vars = { {"X", this->opti.variable(par::x_dim, par::N)} };
		MX cost = nlp::height_error(vars.at("X"), marker_height);

		this->opti.minimize(cost);
		this->opti.subject_to(nlp::joint_constraints(this->vars));
		this->opti.subject_to(nlp::quaternion_mod_constraints(this->vars));
		this->set_initial_guess(par::standing_initial_guess);

		// TODO remove after being done with pixar
		int grf_node_count = static_cast<int>(par::system.grf_nodes.size());
		double mass = par::system.get_mass();
		double penetration = -mass * 9.81 / (grf_node_count * par::grf::k);
		for (const auto& n : par::system.grf_nodes)
		{
			for (int t = 0; t < par::N; ++t)
			{
				MX xt = this->vars.at("X")(Slice(), t);
				MX n_height = n.get().r(xt)(1);
				this->opti.subject_to(n_height > penetration);
			}
		}


		this->set_initial_guess(par::linear_guess);
	}

	HeightTracker::HeightTracker(const std::string& track_file) :
		HeightTracker(io::read_vector_dict(track_file))
	{}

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
		this->opti.minimize(-nlp::com_heights_squared(this->vars));
		this->opti.subject_to(nlp::initial_state(this->vars, guess));
		this->opti.subject_to(nlp::dynamic_constraints(this->vars));
		this->opti.subject_to(nlp::joint_constraints(this->vars));
		// this->opti.subject_to(nlp::com_displacement(this->vars, distance));
		this->opti.subject_to(nlp::general_bounds(this->vars));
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
		if (save_vars) this->save_vars();
	}

	void Problem::save_vars()
	{
		DMDict solution = this->extract_vars();
		for (std::string& var : this->var_names())
			solution[var].to_file(par::dirs.at(var));
		this->report.load_data(solution).dump(par::dirs.at("report"));
	}

	void Problem::setup_solver()
	{
		Dict p_opts = {
			// { "iteration_callback", this->callback},
			// { "iteration_callback_step", 5 },
			{ "iteration_callback_ignore_errors", true },
			{ "expand", true},
			{ "print_time", false },
			{ "verbose_init", true },
			{ "warn_initial_bounds", true }
		};

		Dict s_opts = {
			{ "print_level", 5},
			{ "print_user_options", "yes"},
			{ "fixed_variable_treatment", par::fixed_variable_treatment },
			{ "nlp_scaling_method", par::nlp_scaling_method },
			{ "print_frequency_time", 0 },
			{ "max_iter", par::solver_max_iter }
		};

		this->opti.solver(par::solver, p_opts, s_opts);
		
	}

	void Problem::set_initial_guess(const DMDict& guess)
	{
		for (const auto& v : this->var_names())
		{
			if (!this->vars.at(v).is_symbolic()) continue;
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
			Phi(Slice(), t) = system.Phi(in).at("Phi");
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
			for (const body::Node& n : system.grf_nodes)
				grf(Slice(), t) += evalf(n.grf(X(Slice(), t))(Slice(0, 3)));

		return grf;
	}

	void Problem::save_problem_vars()
	{
		MXDict num_vars;
		for (const auto& k_v : this->vars)
			num_vars[k_v.first] = this->value(k_v.first);
		
		// Revert when dynamic constraints are column-vectors
		// DM dyn_error = horzcat(dynamic_constraints(num_vars, false));
		MX dyn_error = vertcat(dynamic_constraints(num_vars, false));

		evalf(num_vars.at("X")).to_file(par::dirs.at("X"), "txt");
		evalf(num_vars.at("U")).to_file(par::dirs.at("U"), "txt");
		evalf(dyn_error).to_file(par::dirs.at("dyn_error"), "txt");
		if (par::l_dim > 0)
		{
			evalf(num_vars.at("L")).to_file(par::dirs.at("L"), "txt");
			DM C = this->get_constraint_history();
			C.to_file(par::dirs.at("con"), "txt");
		}
		if (system.grf_nodes.size() != 0)
			compute_grf(evalf(num_vars.at("X"))).to_file(par::dirs.at("grf"), "txt");

		io::save_map(this->report.get_params(), par::dirs.at("params"));
	}
	void Problem::report_constraint_derivatives(std::ostream& out)
	{
		MX X = this->vars.at("X");
		MX U = this->vars.at("U");
		MX L = this->vars.at("L");

		MX g = this->opti.g();
		
		out << "Elements of g:\n";
		out << "n\tExpression\tNumerical value:\n";
	
		for (int n = 0; n < g.size1(); ++n)
		{
			MX jg = jacobian(g(n), X);
			
			out << "Constraint number " << n << "\n";
			out << "Jacobian expression:\n" << jg << "\n\n";
			out << "Jacobian value:\n" << this->opti.value(jg) << "\n\n";
		}
	}
	
	void Problem::add_constraints(const MX& con)
	{
		this->opti.subject_to(con);
	}

	void Problem::add_constraints(const std::vector<MX>& cons)
	{
		this->opti.subject_to(cons);
	}

	MocapDataTracker::MocapDataTracker(const MocapData& data)
	{
		this->problem_name = "Mocap data tracker";
		this->vars = {
			{"X", opti.variable(par::u_dim, par::N)},
			{"U", opti.variable(par::u_dim, par::N - 1)},
			{"L", opti.variable(par::l_dim, par::N - 1)},
			{"R", opti.variable(par::r_dim, par::N - 1)}
		};

		MX cost{nlp::mocap_tracking_error(vars.at("X"), data)};

		this->opti.minimize(cost);
		this->opti.subject_to(nlp::dynamic_constraints(this->vars));
		this->opti.subject_to(nlp::joint_constraints(this->vars));
		this->opti.subject_to(nlp::general_bounds(this->vars));
		
		this->set_initial_guess(par::linear_guess);
	}
}