#ifndef NLP_PROBLEM_H
#define NLP_PROBLEM_H

#include <string>
#include <vector>
#include <utility>

#include <casadi/casadi.hpp>

#include "callbacks.h"
#include "constraints.h"
#include "helpers/io.h"
#include "helpers/report.h"

namespace nlp
{
	using namespace casadi;
	using vdict = std::map<std::string, std::vector<double>>;
	using io::MocapData;

	enum problem_status
	{
		not_started,
		failed,
		solution_found
	};

	// Class holding the optimization interface to a problem (opti) and the
	// symbolic variables related to it (vars)
	class Problem 
	{
	protected:
		std::string problem_name = "Base problem";
		problem_status status = problem_status::not_started;
		std::string error_msg;

		Opti opti{};
		MXDict vars;

		io::Report report;

	
	public:
		Problem(bool setup = true)
		{
			if (setup) this->setup_solver();
		}

		DM value(const std::string& k)
		{
			return this->opti.value(this->vars.at(k));
		}

		// Extracts the last numerical value of the variables
		DMDict extract_vars();

		// Tries to solve the problem.
		// If save_bars is true, the problem's last state is saved, whether
		// it reached an optimal solution or not
		void solve(bool save_vars = true, std::ostream& out = std::cout);

		// Configures the solver inside opti as specified in params.h
		void setup_solver();

		// Sets the provided dict as the initial guess
		void set_initial_guess(const DMDict& guess);

		// Returns vector with current variables' names
		std::vector<std::string> var_names();

		// Saves all variables at their corresponding locations in
		// {x,u,l,con}_save_dir
		void save_vars();

		// Displays the status of the problem
		void report_status(std::ostream& out = std::cout);

		// Computes the constraint vector (Phi) for every column vector of the
		// states X.
		DM get_constraint_history();
		
		// Builds a map with the most relevant parameters from param.h
		std::map<std::string, double> get_params() const;

		// Extracts the problem's variables and saves them at {x,u,l,con}_save_dir
		void save_problem_vars();

		// Prints all jacobians. Useful for debugging e.g. faulty initial guesses
		void report_constraint_derivatives(std::ostream& out);

		// Gets reference to optimizer
		const Opti& get_opti() const { return this->opti; };

		// Adds a constraint to the problem
		void add_constraints(const MX& con);
		void add_constraints(const std::vector<MX>& cons);
	};

	// Defines a NLP COM-tracking problem:
	//	min (X-X_track)^2
	//  s.t. Phi(t)
	//		 mod(p(t)) - 1
	// (no dynamic constraints applied)
	// X_track can be given as a file location or directly as a matrix dictionary
	// containing the positions of the nodes along time
	class InverseKinematics : public Problem
	{
	public:
		InverseKinematics(const MocapData& mocap_data = par::mocap_data);
	};

	// Defines a NLP HEIGHT-tracking problem
	//	min (height(X)-prescribed_height)^2
	//  s.t. Phi(t)
	//		 mod(p(t)) - 1
	// (no dynamic constraints applied)
	// X_track can be given as a file location or directly as a vector map with
	// (marker_name_str, height_vector) entries
	class HeightTracker : public Problem
	{
	public:
		HeightTracker(const vdict& marker_height);
		HeightTracker(const std::string& track_file);
	};
	


	// Defines a NLP forward dynamics problem.
	// Implemented as prescribed initial state + control trayectories
	// under joint and dynamic constraints
	class ForwardDynamics : public Problem
	{
	public:
		// Reads initial state from default guesses in namespace par
		ForwardDynamics();
		ForwardDynamics(const DM& U, const DM& x0 = par::x0);
	};

	// Defines a NLP inverse dynamics problem.
	// Includes residual forces at the pelvis.
	//	min constant
	//  s.t. X = X* (X* read from input)
	//		 dyn_rule(t, t+1) for all t
	class InverseDynamics : public Problem
	{
	public:
		InverseDynamics(const DM& X);
	};

	// Defines an NLP control-minimizing problem:
	//	min (control)^2
	//  s.t. Phi = 0
	//		 boundary constraints
	//		 dynamic constraints
	// Initial guess taken as input
	// Initial state (x0) is read from the initial guess and enforced as a 
	// boundary constraint
	class OptimalControl : public Problem
	{
	public:
		OptimalControl(const DMDict& guess);
	};

	class MocapDataTracker : public Problem
	{
	public:
		MocapDataTracker(bool dynamic = true, const MocapData& data = par::mocap_data);
	};
}

#endif // !NLP_PROBLEM_H
