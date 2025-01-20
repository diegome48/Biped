#include "helpers/report.h"
#include "fstream"

namespace io
{
	bool startswith(const std::string& str, char c)
	{
		return str.rfind(c) == 0;
	}

	vec_ts_dict extract_grf(const DM& X)
	{
		vec_ts_dict forces;
		for (const body::Node& n : par::system.grf_nodes)
		{
			DM axis = DM(3, par::N);
			DM origin = DM(3, par::N);
			for (int t = 0; t < par::N; ++t)
			{
				// Computing every node's grf contribution at time t
				DM xt = X(Slice(), t);
				
				axis(Slice(t), Slice()) = n.grf(xt)(Slice(0, 3));
				origin(Slice(t), Slice()) = n.r(xt);
			}
			forces[n.name] = FixedVectorTS{ axis, origin };
		}
		return forces;
	}

	void add_summed_grf(vec_ts_dict& grf, const DM& X)
	{
		const static DM z_vec = { 0.0, 0.0, 0.0 };
		FixedVectorTS grf_c {DM(3, par::N), DM(3, par::N)};
		FixedVectorTS grf_r {DM(3, par::N), DM(3, par::N)};
		FixedVectorTS grf_l {DM(3, par::N), DM(3, par::N)};

		for (int t = 0; t < par::N; ++t)
		{
			DM xt = X(Slice(), t);
			grf_c.origin(Slice(), t) = par::system.com(xt);
			if (par::system.split_grf)
			{
				grf_r.origin(Slice(), t) = par::system.rfoot(xt);
				grf_l.origin(Slice(), t) = par::system.lfoot(xt);
			}
		}
		for (const auto& entry : grf)
		{
			grf_c.axis += entry.second.axis;
			if (par::system.split_grf)
			{
				if (startswith(entry.first, 'r'))
					grf_r.axis += entry.second.axis;
				if (startswith(entry.first, 'l'))
					grf_l.axis += entry.second.axis;
			}
		}
		grf["c"] = grf_c;
		if (!par::system.split_grf) 
			return;
		grf["r"] = grf_r;
		grf["l"] = grf_l;
	}

	vec_ts_dict extract_grm(const DM& X)
	{
		vec_ts_dict moments;
		for (const auto& n : par::system.grf_nodes)
		{
			FixedVectorTS grm{ DM(3, par::N), DM(3, par::N)};
			for (int t = 0; t < par::N; ++t)
			{
				// Computing every node's grm contribution at time t
				DM xt = X(Slice(), t);
				grm.axis(Slice(), t) = n.get().grf(xt)(Slice(3, 6));
				if (startswith(n.get().name, 'r'))
					grm.origin(Slice(), t) = par::system.rfoot(xt);
				if (startswith(n.get().name, 'l'))
					grm.origin(Slice(), t) = par::system.lfoot(xt);
			}
			moments[n.get().name] = grm;
		}
		return moments;
	}

	void add_summed_grm(vec_ts_dict& grm, const DM& X)
	{
		if (!par::system.split_grf) return;

		const static DM z_vec = { 0.0, 0.0, 0.0 };
		FixedVectorTS grm_r { DM(3, par::N), DM(3, par::N) };
		FixedVectorTS grm_l { DM(3, par::N), DM(3, par::N) };

		for (int t = 0; t < par::N; ++t)
		{
			DM xt = X(Slice(), t);
			grm_r.origin(Slice(), t) = par::system.rfoot(xt);
			grm_l.origin(Slice(), t) = par::system.lfoot(xt);
		}

		for (const auto& entry : grm)
		{
			if (startswith(entry.first, 'r'))
				grm_r.axis += entry.second.axis;
			if (startswith(entry.first, 'l'))
				grm_l.axis += entry.second.axis;
		}
		grm["r"] = grm_r;
		grm["l"] = grm_l;
	}

	vec_ts_dict extract_controls(const DMDict& vars)
	{
		vec_ts_dict moments;
		int u_i = 0;
		for (const auto& j : par::system.get_joints())
		{
			Slice u_range = Slice(u_i, u_i + j.second.dof);
			FixedVectorTS control{ DM(3, par::N-1), DM(3, par::N-1) };
			for (int t = 0; t < par::N - 1; ++t)
			{
				const body::Node& n = j.second.nodes.first;
				DMDict in = {
					{"x", vars.at("X")(Slice(), t)},
					{"u", vars.at("U")(u_range, t)}
				};
				DMDict out = j.second.control(in);
				
				control.axis(Slice(), t) = out.at("m");
				control.origin(Slice(), t) = n.r(in.at("x"));
			}
			u_i += j.second.dof;
			moments[j.first] = control;
		}
		
		return moments;
	}

	vec_ts_dict extract_residual_forces(const DMDict& vars)
	{
		vec_ts_dict residuals;
		for (int i = 0; i < par::system.residual_nodes.size(); ++i)
		{
			const body::Node& n = par::system.residual_nodes.at(i);
			FixedVectorTS force { DM(3, par::N-1), DM(3, par::N-1)};
			Slice res_i = Slice(6 * i, 6 * i + 3);
			for (int t = 0; t < par::N-1; ++t)
			{
				force.origin(Slice(), t) = n.r(vars.at("X")(Slice(), t));
			}
			force.axis = vars.at("R")(res_i, Slice());

			residuals[n.name] = force;
			++i;
		}
		return residuals;
	}

	vec_ts_dict extract_residual_moments(const DMDict& vars)
	{
		vec_ts_dict residuals;
		for (int i = 0; i < par::system.residual_nodes.size(); ++i)
		{
			FixedVectorTS moment{DM(3, par::N-1), DM(3, par::N-1)};
			Slice res_i = Slice(6 * i + 3, 6 * i + 6);
			const body::Node& n = par::system.residual_nodes.at(i);
			for (int t = 0; t < par::N - 1; ++t)
			{
				DM xt = vars.at("X")(Slice(), t);
				DM axis_local = vars.at("R")(res_i, t);
				moment.axis(Slice(), t) = mtimes(n.A(xt), axis_local);
				moment.origin = n.r(xt);
			}
			residuals[n.name] = moment;
		}
		return residuals;
	}

	vec_ts_dict extract_positions(const DM& X)
	{
		vec_ts_dict positions;
		for (const auto& s : par::system.get_all_segments())
		{
			for (const auto& node_name : s.second.get_node_names())
			{
				const auto& n = s.second.get_node(node_name);
				FixedVectorTS node_pos{ DM (3, par::N) };
				for (int t = 0; t < par::N; ++t)
				{
					node_pos.axis(Slice(), t) = n.r(X(Slice(), t));
				}
				positions[node_name] = node_pos;
			}
		}

		FixedVectorTS com{DM(3, par::N)};
		for (int t = 0; t < par::N; ++t)
		{
			com.axis(Slice(), t) = par::system.com(X(Slice(), t));
		}
		positions["com"] = com;
		return positions;
	}

	vec_ts_dict extract_velocities(const DM& X)
	{
		vec_ts_dict velocities;
		for (const auto& s : par::system.get_all_segments())
		{
			for (const auto& node_name : s.second.get_node_names())
			{
				const auto& n = s.second.get_node(node_name);
				FixedVectorTS node_vel {DM(3, par::N), DM(3, par::N)};
				for (int t = 0; t < par::N; ++t)
				{
					node_vel.origin(Slice(), t) = n.r(X(Slice(), t));
					node_vel.axis(Slice(), t) = n.rdot(X(Slice(), t));
				}
				velocities[node_name] = node_vel;
			}
		}
		
		FixedVectorTS com_vel{ DM(3, par::N), DM(3, par::N) };
		for (int t = 0; t < par::N; ++t)
		{
			com_vel.axis(Slice(), t) = par::system.com_v(X(Slice(), t));
			com_vel.origin(Slice(), t) = par::system.com(X(Slice(), t));
		}
		velocities["com"] = com_vel;
		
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
}