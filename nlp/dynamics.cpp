#include "dynamics.h"
#include "body/body.h"
#include "params.h"
#include "helpers/linalg.h"

namespace dyn
{
	static const body::Body& system = par::system;

	Function get_b_functor()
	{
		MX v = MX::sym("v", par::v_dim, 1);
		MX b = MX(par::v_dim, 1);

		static const int block_size = par::v_dim / system.seg_count;
		for (int i = 0; i < system.seg_count; ++i)
		{
			Slice range = Slice(i * block_size + 3, i * block_size + 6);

			DM Ji = system.get_mass_matrix()(range, range);
			MX wi = v(range);

			b(range) = mtimes(skew(wi), mtimes(Ji, wi));
		}

		return Function("getb",
			{ v }, { b },
			{ "v" }, { "b" });
	}

	Function b_functor = get_b_functor();

	Function get_system_equation_functor()
	{
		// Declaration of inputs
		MX x = MX::sym("x", par::x_dim);
		MX u = MX::sym("u", par::u_dim);
		MX l = MX::sym("l", par::l_dim);
		MX r = MX::sym("r", par::r_dim);

		// Extraction of q and v for direct use
		MX q = x(Slice(0, par::q_dim));
		if (par::force_unit_quaternion)
			q = alg::normalize_quaternions(q);
		MX v = x(Slice(par::q_dim, par::x_dim));

		// Computation of B
		MX B = system.B({ {"x", x} }).at("B");
		// Computation of applied forces
		MXDict in = { { "x", x }, { "u", u }, { "r", r } };
		MX app_forces = system.app_forces(in).at("g");

		// Computation of the b term
		MX b = b_functor({ {"v", v} }).at("b");

		// Computation of the raw accelerations
		MXDict acc_input = MXDict({
			{"l", l},
			{"g", app_forces},
			{"b", b},
			{"B", B},
			});

		MX vdot = system.acceleration_functor(acc_input).at("vdot");

		// Transformation from v to qdot
		MX qdot = mtimes(alg::tangent_matrix(q), v);
		MX xdot = vertcat(qdot, vdot);

		return Function(
			"system_equation",
			{ x, u, l, r },
			{ xdot },
			{ "x", "u", "l", "r"},
			{ "xdot" }
		);
	}

	Function system_equation = get_system_equation_functor();

	Function get_step_integrator()
	{
		// For now a simple forward Euler, see what happens
		MX xt = MX::sym("xt", par::x_dim);
		MX ut = MX::sym("ut", par::u_dim);
		MX lt = MX::sym("lt", par::l_dim);

		MXDict inputs = { {"x", xt}, {"u", ut}, {"l", lt} };
		MX xdot = system_equation(inputs).at("xdot");

		MX xn = xt + par::h * xdot;

		return Function("step_integrator",
			{ xt, ut, lt },
			{ xn },
			{ "xt", "ut", "lt" },
			{ "xn" }
		);
	}

	Function step_integrator = get_step_integrator();

	Function get_euler_forward()
	{
		MX xa = MX::sym("xa", par::x_dim, 1);
		MX ua = MX::sym("ua", par::u_dim, 1);
		MX la = MX::sym("la", par::l_dim, 1);
		MX ra = MX::sym("ra", par::r_dim, 1);
		MX xb = MX::sym("xb", par::x_dim, 1);
		
		// compute time derivative at first point
		MXDict state = { {"x", xa}, {"u", ua}, {"l", la}, {"r", ra} };
		MX xdot = system_equation(state).at("xdot");

		MX error_vector = xb - xa - par::h * xdot;
		MX error_scalar = sumsqr(error_vector);

		return Function(
			"euler_forward",
			{ xa, xb, ua, la, ra },
			{ error_vector, error_scalar },
			{ "xa", "xb", "ua", "la", "ra"},
			{ "error_vector", "error_scalar" }
		);
	}

	Function get_euler_midpoint()
	{
		MX xa = MX::sym("xa", par::x_dim, 1);
		MX ua = MX::sym("ua", par::u_dim, 1);
		MX la = MX::sym("la", par::l_dim, 1);
		MX ra = MX::sym("ra", par::r_dim, 1);

		MX xb = MX::sym("xb", par::x_dim, 1);
		MX ub = MX::sym("ub", par::u_dim, 1);
		MX lb = MX::sym("lb", par::l_dim, 1);
		MX rb = MX::sym("rb", par::r_dim, 1);

		// Compute average xdot and xdot at x_mid
		MX xdot_mid_model = (xb - xa) / par::h;
		MX xdot_mid_system = system_equation({
			{ "x", (xa + xb) / 2 },
			{ "u", (ua + ub) / 2 },
			{ "l", (la + lb) / 2 },
			{ "r", (ra + rb) / 2 }
		}).at("xdot");

		MX error = xdot_mid_model - xdot_mid_system;

		return Function(
			"euler_midpoint",
			{ xa, ua, la, ra, xb, ub, lb, rb },
			{ error, sumsqr(error) },
			{ "xa", "ua", "la", "ra", "xb", "ub", "lb", "rb"},
			{ "error_vector", "error_scalar" }
		);
	}

	// CURRENT VERSION
	// Implemented from "An Introduction to Trajectory Optimization", Matthew
	// Kelly, 2017. 
	// x_mid is computed from x_a, x_b, f_a, f_b as in the paper's eq. 4.4.
	// u_mid is just (u_a + u_b) / 2 -> This makes controls piecewise linear
	// f_mid = f(x_mid, u_mid, lambda_mid)
	Function get_hermite_simpson()
	{
		MX xa = MX::sym("xa", par::x_dim, 1);
		MX ua = MX::sym("ua", par::u_dim, 1);
		MX la = MX::sym("la", par::l_dim, 1);
		MX ra = MX::sym("ra", par::r_dim, 1);

		MX xb = MX::sym("xb", par::x_dim, 1);
		MX ub = MX::sym("ub", par::u_dim, 1);
		MX lb = MX::sym("lb", par::l_dim, 1);
		MX rb = MX::sym("rb", par::r_dim, 1);

		MX f_a = system_equation({
				{"x", xa},
				{"u", ua},
				{"l", la},
				{"r", ra}
			}).at("xdot");

		MX f_b = system_equation({
			{"x", xb},
			{"u", ub},
			{"l", lb},
			{"r", rb}
			}).at("xdot");

		MX x_mid = (xa + xb) / 2.0 + (f_a - f_b) * par::h / 8.0;
		MX f_mid = system_equation({
			{"x", x_mid},
			{"u", (ua + ub) / 2.0},
			{"l", (la + lb) / 2.0},
			{"r", (ra + rb) / 2.0}
			}).at("xdot");

		MX error_vector = xb - xa - (par::h/6.0) * (f_a + 4*f_mid + f_b);
		MX error_scalar = sumsqr(error_vector);

		return Function(
			"hermite_simpson",
			{ xa, ua, la, ra, xb, ub, lb, rb },
			{ error_vector, error_scalar },
			{ "xa", "ua", "la", "ra", "xb", "ub", "lb", "rb"},
			{ "error_vector", "error_scalar" }
		);
	}

	Function get_dynamic_rule(bool last)
	{
		if (last)
			return get_euler_forward();

		switch (par::dyn_rule)
		{
		case par::euler_forward:
			return get_euler_forward();
		case par::euler_midpoint:
			return get_euler_midpoint();
		case par::hermite_simpson:
			return get_hermite_simpson();
		default:
			std::cerr << "Dynamic rule not defined." << std::endl;
			break;
		}
	}
}

