#include "cost_functions.h"

#include "body/params.h"
#include <stdexcept>

namespace nlp
{
	MX controls_squared(const MXDict& vars)
	{
		const double norm = 1.0 / (par::N * par::N);
		MX cost = norm * sumsqr(vars.at("U"));

		return cost;
	}

	MX body_com_tracking_error(const MXDict& all_vars, const io::matrix_dict& markers)
	{
		assert(markers.find("com") != markers.end() && "marker matrix dictionary does not contain a \"com\" entry");
		MX error = 0;
		for (int i = 0; i < par::N; ++i)
		{
			MX xt = all_vars.at("X")(Slice(), i);
			MX r_state = par::system.com(xt);
			DM r_marker{ markers.at("com")[i] };
			error += sumsqr(r_state - r_marker);
		}
		return error;
	}

	MX marker_tracking_error(const MXDict& all_vars, const io::matrix_dict& markers, bool missing_marker_panic)
	{
		MX error = 0;
		for (const auto& k_v : markers)
		{
			assert(k_v.second.size() == par::N && "Vectors in the Mocap data file do not have matching lengths.");
			std::string node_name = k_v.first;
			if (node_name == "com")
			{
				error += body_com_tracking_error(all_vars, markers);
				continue;
			}

			if (!par::system.contains_node(node_name))
			{
				if (missing_marker_panic)
					throw std::invalid_argument("Marker \"" + node_name + "\" is not found in body.");
				continue;
			}
			
			const body::Node& n = par::system.find_node(node_name);

			for (int i = 0; i < par::N; ++i)
			{
				MX xt = all_vars.at("X")(Slice(), i);
				MX r_state = n.r(xt);
				DM r_marker{ k_v.second[i] };
				error += sumsqr(r_state - r_marker);
			}
		}
		return error;
	}

	MX grf_tracking_error(const MXDict& all_vars, const io::matrix_dict& grf_data, bool only_vertical)
	{
		DM grf_left = DM(grf_data.at("left")).T();
		DM grf_right = DM(grf_data.at("right")).T();
		MX cost{ 0.0 };
		for (int t = 0; t < par::N; ++t)
		{
			for (par::Side side : {par::Side::left, par::Side::right})
			{
				MX xt = all_vars.at("X")(Slice(), t);
				MX model_grf = par::system.grf_side(xt, side);
				DM mocap_grf = side == par::Side::left ? grf_left(Slice(), t) : grf_right(Slice(), t);
				cost += only_vertical? sumsqr(mocap_grf(1) - model_grf(1)) : sumsqr(mocap_grf - model_grf);
			}
		}
		return cost;
	}
}
