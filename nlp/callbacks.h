#ifndef CALLBACKS_H
#define CALLBACKS_H

#include <memory>
#include <casadi/casadi.hpp>
#include "helpers/report.h"

namespace nlp
{
	using namespace casadi;

	// Callback class to extract all variables from the solver
	class MyCallback : public Callback
	{
	private:
		io::Report report;
		const std::unique_ptr<Opti> opti;
		const int var_count = par::N * par::x_dim + (par::N - 1) * par::l_dim;
		const std::vector<std::pair<casadi_int, casadi_int>> sizes {
			{ var_count, 1},
			{ 1, 1 },
			{ var_count, 1 },
			{ var_count, 1},
			{ var_count, 1},
			{ 0, 1 }
		};

	public:
		MyCallback(const std::string& name, 
			const Opti& opti,
			const Dict& opts = Dict())
			: opti(std::make_unique<Opti>(opti))
		{
			this->construct(name, opts);
		}

		~MyCallback() override {}

		casadi_int get_n_in()  override { return nlpsol_n_out(); }
		casadi_int get_n_out() override { return 1; }
		std::string get_name_in(casadi_int i) override { return nlpsol_out(i); }
		std::string get_name_out(casadi_int i) override { return "callback_flag"; }
		void init() override {}

		std::vector<DM> eval(const std::vector<DM>& arg) const override 
		{
			std::cout << "calling eval" << std::endl;
			const DM& x = arg.at(0);
			return { DM(1) };
		}
		Sparsity get_sparsity_in(casadi_int i) override 
		{ 
			return Sparsity::dense( this->sizes.at(i) );
		}
		Sparsity get_sparsity_out(casadi_int i) override 
		{ 
			return Sparsity::dense(1, 1); 
		}
	};
}

#endif // !CALLBACKS_H
