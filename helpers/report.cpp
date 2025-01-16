#include "helpers/report.h"
#include "fstream"

namespace io
{
	bool startswith(const std::string& str, char c)
	{
		return str.rfind(c) == 0;
	}

	v_series_dict extract_grf(const DM& X)
	{
		v_series_dict forces;
		for (const body::Node& n : par::system.grf_nodes)
		{
			forces[n.name] = {};
			for (int t = 0; t < par::N; ++t)
			{
				// Computing every node's grf contribution at time t
				DM xt = X(Slice(), t);
				
				DM axis = n.grf(xt)(Slice(0, 3));
				DM origin = n.r(xt);
				forces[n.name].push_back(Vector{ axis, origin });
			}
		}
		return forces;
	}

	void add_summed_grf(v_series_dict& grf, const DM& X)
	{
		const static DM z_vec = { 0.0, 0.0, 0.0 };
		std::vector<Vector> grf_c;
		std::vector<Vector> grf_r;
		std::vector<Vector> grf_l;

		for (int t = 0; t < par::N; ++t)
		{
			DM xt = X(Slice(), t);
			grf_c.push_back(Vector{ z_vec, par::system.com(xt) });
			if (par::system.split_grf)
			{
				grf_r.push_back(Vector{ z_vec, par::system.rfoot(xt) });
				grf_l.push_back(Vector{ z_vec, par::system.lfoot(xt) });
			}
			for (const auto& entry : grf)
			{
				grf_c.at(t).axis += entry.second.at(t).axis;
				if (par::system.split_grf)
				{
					if (startswith(entry.first, 'r'))
						grf_r.at(t).axis += entry.second.at(t).axis;
					if (startswith(entry.first, 'l'))
						grf_l.at(t).axis += entry.second.at(t).axis;
				}
			}
		}
		grf["c"] = grf_c;
		if (!par::system.split_grf) return;
		grf["r"] = grf_r;
		grf["l"] = grf_l;
	}

	v_series_dict extract_grm(const DM& X)
	{
		v_series_dict moments;
		for (const auto& n : par::system.grf_nodes)
		{
			moments[n.get().name] = {};
			for (int t = 0; t < par::N; ++t)
			{
				// Computing every node's grm contribution at time t
				DM xt = X(Slice(), t);
				DM axis = n.get().grf(xt)(Slice(3, 6));
				DM origin { 0.0, 0.0, 0.0 };
				if (startswith(n.get().name, 'r'))
					origin = par::system.rfoot(xt);
				if (startswith(n.get().name, 'l'))
					origin = par::system.lfoot(xt);

				moments[n.get().name].push_back(Vector{ axis, origin });
			}
		}
		return moments;
	}

	void add_summed_grm(v_series_dict& grm, const DM& X)
	{
		if (!par::system.split_grf) return;

		const static DM z_vec = { 0.0, 0.0, 0.0 };
		std::vector<Vector> grm_r;
		std::vector<Vector> grm_l;

		for (int t = 0; t < par::N; ++t)
		{
			DM xt = X(Slice(), t);
			grm_r.push_back(Vector{ z_vec, par::system.rfoot(xt) });
			grm_l.push_back(Vector{ z_vec, par::system.lfoot(xt) });
			for (const auto& entry : grm)
			{
				if (startswith(entry.first, 'r'))
					grm_r.at(t).axis += entry.second.at(t).axis;
				if (startswith(entry.first, 'l'))
					grm_l.at(t).axis += entry.second.at(t).axis;
			}
		}
		grm["r"] = grm_r;
		grm["l"] = grm_l;
	}

	v_series_dict extract_controls(const DMDict& vars)
	{
		v_series_dict moments;
		int u_i = 0;
		for (const auto& j : par::system.get_joints())
		{
			Slice u_range = Slice(u_i, u_i + j.second.dof);
			for (int t = 0; t < par::N - 1; ++t)
			{
				const body::Node& n = j.second.nodes.first;
				DMDict in = {
					{"x", vars.at("X")(Slice(), t)},
					{"u", vars.at("U")(u_range, t)}
				};
				DMDict out = j.second.control(in);
				Vector v{out.at("m"), n.r(in.at("x"))};
				moments[j.first].push_back(v);
			}
			u_i += j.second.dof;
		}
		
		return moments;
	}

	v_series_dict extract_residual_forces(const DMDict& vars)
	{
		v_series_dict forces;
		int node_i = 0;
		for (const auto& n : par::system.residual_nodes)
		{
			forces[n.get().name] = {};
			Slice res_i = Slice(6 * node_i, 6 * node_i + 3);
			for (int t = 0; t < par::N-1; ++t)
			{
				DM axis = vars.at("R")(res_i, t);
				DM origin = n.get().r(vars.at("X")(Slice(), t));
				forces[n.get().name].push_back(Vector{ axis, origin });
			}
			++node_i;
		}
		return forces;
	}

	v_series_dict extract_residual_moments(const DMDict& vars)
	{
		v_series_dict moments;
		int node_i = 0;
		for (const auto& n : par::system.residual_nodes)
		{
			moments[n.get().name] = {};
			Slice res_i = Slice(6 * node_i + 3, 6 * node_i + 6);
			for (int t = 0; t < par::N - 1; ++t)
			{
				DM xt = vars.at("X")(Slice(), t);
				DM axis_local = vars.at("R")(res_i, t);
				DM axis = mtimes(n.get().A(xt), axis_local);
				DM origin = n.get().r(xt);
				moments[n.get().name].push_back(Vector{ axis, origin });
			}
			++node_i;
		}
		return moments;
	}

	v_series_dict extract_positions(const DM& X)
	{
		v_series_dict positions;
		for (const auto& s : par::system.get_all_segments())
		{
			for (const auto& node_name : s.second.get_node_names())
			{
				const auto& n = s.second.get_node(node_name);
				positions[node_name] = {};
				for (int t = 0; t < par::N; ++t)
				{
					DM r = n.r(X(Slice(), t));
					positions[node_name].push_back(Vector{ r });
				}
			}
		}

		positions["com"] = {};
		for (int t = 0; t < par::N; ++t)
		{
			DM r_com = par::system.com(X(Slice(), t));
			positions["com"].push_back(Vector{r_com});
		}
		return positions;
	}

	v_series_dict extract_velocities(const DM& X)
	{
		v_series_dict velocities;
		for (const auto& s : par::system.get_all_segments())
		{
			for (const auto& node_name : s.second.get_node_names())
			{
				const auto& n = s.second.get_node(node_name);
				velocities[node_name] = {};
				for (int t = 0; t < par::N; ++t)
				{
					DM origin = n.r(X(Slice(), t));
					DM v = n.rdot(X(Slice(), t));
					velocities[node_name].push_back(Vector{ v, origin });
				}
			}
		}
		
		velocities["com"] = {};
		for (int t = 0; t < par::N; ++t)
		{
			DM r_com = par::system.com(X(Slice(), t));
			DM rdot_com = par::system.com_v(X(Slice(), t));
			velocities["com"].push_back(Vector{ rdot_com, r_com });
		}
		return velocities;
	}

	Report& Report::load_data(const DMDict& vars)
	{
		if (vars.find("X") == vars.end())
		{
			std::cerr << "Provided variables didn't contain position.\n";
			std::cerr << "No data can be computed." << std::endl;
			return *this;
		}
		
		this->data["grf"] = extract_grf(vars.at("X"));
		add_summed_grf(this->data["grf"], vars.at("X"));
		this->data["grm"] = extract_grm(vars.at("X"));
		add_summed_grm(this->data["grm"], vars.at("X"));
		this->data["positions"] = extract_positions(vars.at("X"));
		this->data["velocities"] = extract_velocities(vars.at("X"));
		
		if (vars.find("U") != vars.end())
			this->data["controls"] = extract_controls(vars);
		
		if (vars.find("R") != vars.end())
		{
			this->data["residual_forces"] = extract_residual_forces(vars);
			this->data["residual_moments"] = extract_residual_moments(vars);
		}
		return *this;
	}

	std::map<std::string, double> Report::get_params() const
	{
		return {
			{"split_grf", par::system.split_grf},
			{"ti", par::ti},
			{"tf", par::tf},
			{"N", par::N},
			{"integration_substeps", par::integration_substeps},
			{"max_control", par::max_control},
			{"grf_k", par::grf::k},
			{"grf_cv", par::grf::cv},
			{"grf_ch", par::grf::ch},
			{"grf_mu", par::grf::mu},
			{"grf_zero", par::grf::zero},
			{"grf_tan_steep", par::grf::tan_steep},
		};
	}

	json Report::build_json(bool include_mocap) const
	{
		json j;
		for (const auto& tag_data : this->data)
		{
			std::string tag = tag_data.first;
			j[tag] = {};
			for (const auto& node_data : tag_data.second)
			{
				std::string node = node_data.first;
				j[tag][node] = {};
				for (const Vector& v : node_data.second)
					j[tag][node].push_back(v.to_json());
			}
		}
		j["parameters"] = this->get_params();
		j["t"] = par::t;

		if (include_mocap)
		{
			j["mocap_markers"] = par::mocap_data.markers;
			j["mocap_grf"] = par::mocap_data.grf;
		}
		return j;
}

	void Report::dump(const std::string& file_destination)
	{
		io::save_map(this->build_json(), file_destination);
		this->data = {};
	}

	std::ostream& operator<<(std::ostream& out, const Vector& v)
	{
		out << "Vector{ axis: " << v.axis << ", origin: " << v.origin;
		out << " }" << std::endl;
		return out;
	}
}