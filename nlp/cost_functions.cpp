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

	MX com_heights_squared(const MXDict& vars)
	{
		const static double norm = 1 / par::N;
		MX cost{ 0 };
		for (int t = 0; t < par::N; ++t)
		{
			MX xt = vars.at("X")(Slice(), t);
			cost += sumsqr(par::system.com(xt)(1));
		}

		return norm * cost;
	}

	MX marker_tracking_error(const MX& X, const io::matrix_dict& markers, bool missing_marker_panic)
	{
		MX error = 0;
		MX r_state;
		for (const auto& k_v : markers)
		{
			std::string node_name = k_v.first;
			DM marker_positions = DM(k_v.second);
			for (int i = 0; i < par::N; ++i)
			{
				if (node_name == "com")
				{
					r_state = par::system.com(X(Slice(), i));
				}
				else if (!par::system.contains_node(node_name))
				{
					if (missing_marker_panic) throw std::runtime_error("Marker node " + node_name + " not found in body definition.\n");
					continue;
				}
				else
				{
					r_state = par::system.get_node(k_v.first).r(X(Slice(), i));
				}

				DM r_marker = marker_positions(Slice(), i);
				error += sumsqr(r_state - r_marker);
			}
		}

		return error;
	}

	MX grf_tracking_error(const MX& X, const io::matrix_dict& grf_data)
	{
		MX error = 0;
		
		for (int i = 0; i < par::N; ++i)
		{
			MX xt = X(Slice(), i);

			DUMP(i);
			DUMP(grf_data.at("left").at(i));
			DM left_data = DM(grf_data.at("left").at(i));
			MX left_state = par::system.grf_side(xt, true);
			error += sumsqr(left_data - left_state);
		
			DM right_data = grf_data.at("right").at(i);
			MX right_state = par::system.grf_side(xt, false);
			error += sumsqr(right_data - right_state);
		}

		return error;
	}

	MX mocap_tracking_error(const MX& X, const io::MocapData& mocap_data)
	{
		MX marker{ marker_tracking_error(X, mocap_data) };
		MX grf{ grf_tracking_error(X, mocap_data) };
		return marker + grf;
	}

	MX height_error(const MX& X, const vdict& marker_heights, bool warn_unrecognized)
	{
		MX error = 0;
		for (const auto& k_v : marker_heights)
		{
			// Unrecognized vectors as nodes are ignored (e.g. time vector)
			if (!par::system.contains_node(k_v.first))
			{
				if (warn_unrecognized)
					std::cerr << "Unrecognized node at height_error: " + k_v.first << std::endl;
				continue;
			}
			std::vector<double> marker_height{ k_v.second };
			for (int i = 0; i < par::N; ++i)
			{
				MX state_height = k_v.first == "com" ?
					par::system.com(X(Slice(), i))(1) :
					par::system.get_node(k_v.first).r(X(Slice(), i))(1);
				error += sumsqr(marker_height[i] - state_height);
			}
		}

		return error;
	}
}
