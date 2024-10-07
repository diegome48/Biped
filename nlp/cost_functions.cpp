#include "cost_functions.h"

#include "body/params.h"
#include <stdexcept>

namespace nlp
{
	MX controls_squared(const MXDict& vars)
	{
		const static double norm = pow(par::control_norm / par::N, 2);
		MX cost = norm * sumsqr(vars.at("U"));

		return cost;
	}

	MX marker_tracking_error(const MXDict& all_vars, const io::matrix_dict& markers, bool missing_marker_panic)
	{
		MX error = 0;
		for (const auto& k_v : markers)
		{
			assert(k_v.second.size() == par::N && "Vectors in the Mocap data file do not have matching lengths.");
			std::string node_name = k_v.first;
			const body::Node* n = par::system.find_node(node_name);
			if (!n && node_name != "com")
				continue;
			for (int i = 0; i < par::N; ++i)
			{
				MX xt = all_vars.at("X")(Slice(), i);
				MX r_state = (node_name == "com") ?
					par::system.com(xt) :
					n->r(xt);

				DM r_marker{ k_v.second[i] };
				error += sumsqr(r_state - r_marker);
			}
		}

		return error;
	}

	MX grf_tracking_error(const MXDict& all_vars, const io::matrix_dict& grf_data, bool only_vertical)
	{
		MX error = 0;
		
		for (int i = 0; i < par::N; ++i)
		{
			MX xt = all_vars.at("X")(Slice(), i);

			DM left_data = DM(grf_data.at("left").at(i));
			MX left_state = par::system.grf_side(xt, true);
			error += only_vertical ? 
				sumsqr(left_data(1) - left_state(1)) :
				sumsqr(left_data - left_state);
		
			DM right_data = grf_data.at("right").at(i);
			MX right_state = par::system.grf_side(xt, false);
			error += only_vertical ?
				sumsqr(right_data(1) - right_state(1)) :
				sumsqr(right_data - right_state);
		}

		return error;
	}

	MX mocap_tracking_error(const MXDict& all_vars, const Weights& w, const io::MocapData& mocap_data, bool only_vertical_grf)
	{
		MX marker{ marker_tracking_error(all_vars, mocap_data) };
		MX grf{ grf_tracking_error(all_vars, mocap_data, only_vertical_grf) };
		return w.markers * marker + w.grf * grf;
	}
}
