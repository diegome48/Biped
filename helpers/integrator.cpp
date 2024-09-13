#include "helpers/integrator.h"

#include <fstream>
#include "body/body.h"
#include "params.h"
#include "helpers/linalg.h"
#include "nlp/dynamics.h"


namespace integrate
{
	static const body::Body& system = par::system;
	DMDict acceleration(const DM& x, const DM& u)
	{
		DM q = x(Slice(0, par::q_dim));
		DM v = x(Slice(par::q_dim, par::x_dim));
		DMDict inputs = { {"x", x} };
		DMDict outputs;
		// Compute constraint-related magnitudes
		outputs = system.B(inputs);
		DM B = outputs.at("B");
		outputs = system.gamma(inputs);
		DM gamma = outputs.at("gamma");

		// Computation of applied forces and b term
		inputs["u"] = u;
		outputs = system.app_forces(inputs);
		DM app_forces = outputs.at("g");
		outputs = dyn::b_functor(DMDict({ {"v", v} }));
		DM b = outputs.at("b");

		// Assemble the linear equation system A * vdot = c
		DM A = horzcat(
			vertcat(system.get_mass_matrix(), B),
			vertcat(B.T(), DM(par::l_dim, par::l_dim))
		);
		
		DM c = vertcat(app_forces - b, gamma);

		Linsol solver = Linsol("linear_solver", "csparse", A.sparsity());
		
		// Solve
		DM solution = solver.solve(A, c);
		DM vdot = solution(Slice(0, par::v_dim));
		DM lambda = - solution(Slice(par::v_dim, par::v_dim + par::l_dim));

		return { {"vdot", vdot}, {"lambda", lambda } };
	}

	DMDict system_function(const DM& x, const DM& u)
	{
		DM q = x(Slice(0, par::q_dim));
		if (par::force_unit_quaternion)
			q = alg::normalize_quaternions(q);
		DM v = x(Slice(par::q_dim, par::x_dim));

		DM qdot = mtimes(alg::tangent_matrix(q), v);
		DMDict acc = acceleration(x, u);

		DMDict result;
		result["xdot"] = vertcat(qdot, acc.at("vdot"));
		result["lambda"] = acc.at("lambda");
		return result;
	}

	DMDict step_integrator(const DM& x, const DM& u)
	{
		const static double dt = par::h / par::integration_substeps;
		
		DMDict outputs = system_function(x, u);
		DM lambda = outputs.at("lambda");
		
		static int i = 1;
		int s = 0;
		std::cout << "Step " << ++i << "/" << par::N << std::endl;
		DM xn = x;
		if (par::fd_integration == par::euler)
		{
			for (int i = 0; i < par::integration_substeps; ++i)
			{
				std::cout << "\t substep " << ++s << "/" << par::integration_substeps << std::endl;
				DM x_in = xn;
				outputs = system_function(x_in, u);
				xn += outputs.at("xdot") * dt;
			}

			return { {"xn", xn}, {"lambda", lambda} };
		}

		for (int i = 0; i < par::integration_substeps; ++i)
		{
			std::cout << "\t substep " << ++s << "/" << par::integration_substeps << std::endl;
			DM x_in = xn;
			outputs = system_function(x_in, u);
			DM k1 = outputs.at("xdot");
		 
			x_in = xn + k1 * dt / 2.0;
			outputs = system_function(x_in, u);
			DM k2 = outputs.at("xdot");
		 	
			x_in = xn + k2 * dt / 2.0;
			outputs = system_function(x_in, u);
			DM k3 = outputs.at("xdot");
		 
			x_in = xn + k3 * dt;
			outputs = system_function(x_in, u);
			DM k4 = outputs.at("xdot");
		 
			xn += (k1 + 2*k2 + 2*k3 + k4) * dt / 6.0;
		}
		
		return { {"xn", xn}, {"lambda", lambda} };
	}

	// U and L are padded with a row of 0s at the end for convenience,
	// so that they can be vertically concatenated with X into the state matrix
	DMDict integrate_all(const DM& U)
	{
		DMDict state = {
			{"X", DM(par::x_dim, par::N)},
			{"U", U},
			{"L", DM(par::l_dim, par::N-1)}
		};
		
		state.at("X")(Slice(), 0) = par::x0;

		try
		{
			for (int t = 0; t < par::N - 1; ++t)
			{
				DM xt = state.at("X")(Slice(), t);
				DM ut = state.at("U")(Slice(), t);
				DMDict integrated = step_integrator(xt, ut);
				state.at("X")(Slice(), t + 1) = integrated.at("xn");
				state.at("L")(Slice(), t) = integrated.at("lambda");
			}
		}
		catch (const std::exception& ex)
		{
			std::cerr << ex.what() << std::endl;
			return state;
		}
		
		return state;
	}

	// Computes the modulus of every constraint along time
	DM get_constraints(const DM& X)
	{
		DM cons = DM(par::l_dim, par::N);

		for (int t = 0; t < par::N; ++t)
		{
			DMDict input = {{"x", X(Slice(), t)}};
			cons(Slice(), t) = system.Phi(input).at("Phi");
		}

		return cons;
	}

	void save_state(const DMDict& state)
	{
		state.at("X").to_file(x_save_dir, "txt");
		state.at("U").to_file(u_save_dir, "txt");
		if (par::l_dim > 0)
		{
			state.at("L").to_file(l_save_dir, "txt");
			get_constraints(state.at("X"))
				.to_file(con_save_dir, "txt");
		}
	}

	void compute_feasible_state(bool overwrite, const DM& U)
	{
		if (!overwrite)
		{
			std::ifstream infile(x_save_dir);
			bool file_exists = infile.good();
			infile.close();
			if (file_exists)
				return;
		}
		save_state(integrate_all(U));
	}

	DM read_matrix(const std::string& filename)
	{
		std::vector<std::vector<double>> mat;
		std::ifstream file(filename);
		std::string current_line;

		while (std::getline(file, current_line))
		{
			std::vector<double> current_row;
			std::stringstream line_stream(current_line);

			double element;
			while (line_stream >> element)
				current_row.push_back(element);

			mat.push_back(current_row);
		}

		return DM(mat);
	}

	DMDict load_last_state()
	{
		DM X = read_matrix(x_save_dir);
		DM U = read_matrix(u_save_dir);
		DM L = read_matrix(l_save_dir);
	
		return DMDict({
			{"X", X},
			{"U", U},
			{"L", L}
			});
	}
	DM compute_V(const DM& Q)
	{
		DM V(par::v_dim, par::N);
		// First and last timesteps cannot be computed with previous/next point
		DM qdot = (Q(Slice(), 1) - Q(Slice(), 0)) / par::h;
		V(Slice(), 0) = evalf(alg::qdot_to_w(Q(Slice(), 0), qdot));
		qdot = (Q(Slice(), par::N-1) - Q(Slice(), par::N-2)) / par::h;
		V(Slice(), par::N-1) = evalf(alg::qdot_to_w(Q(Slice(), par::N-1), qdot));

		for (int t = 0; t < par::N-1; ++t)
		{
			qdot = (Q(Slice(), t + 1) - Q(Slice(), t - 1)) / (2 * par::h);
			V(Slice(), t) = evalf(alg::qdot_to_w(Q(Slice(), t), qdot));
		}

		return V;
	}
}