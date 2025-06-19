#ifndef IO_HELPER_HPP
#define IO_HELPER_HPP

#include "body/body.h"
#include "settings.h"
#include <nlohmann/json.hpp>
#include <map>
#include <fstream>
#include <string>
#include <sstream>

namespace io
{
	using nlohmann::json;
	using body::body_input;
	using body::sdict;
	using body::vdict;
	using body::jdict;
	using body::nodelocs;
	using vec = std::vector<double>;
	using matrix_dict = std::map<std::string, std::vector<vec>>;

	// All input heights are given in m for a participant of height REF_HEIGHT.
	// Different heights are linearly scaled.
	constexpr double REF_HEIGHT = 1.75;
	
	// Reads a json file from a filename
	inline json read_json(const std::string& filename)
	{
		std::ifstream f(filename);
		json j = json::parse(f);
		f.close();

		return j;
	}

	// Saves a map of types <string, double> into a json-formatted file in
	// filename. NO CHECKING for filename
	inline void save_map(const json& j, const std::string& filename)
	{
		std::ofstream fs(filename);
		fs << j << std::endl;
		fs.close();
	}

	// Saves a map into json file
	template <class T>
	inline void save_map(const std::map<std::string, T>& m,
		const std::string& filename)
	{
		save_map(json(m), filename);
	}

	// Reads a json file containing string-matrix entries
	// Matrices must be specified in lists of lists.
	inline matrix_dict read_matrix_dict(const json& j)
	{
		matrix_dict md;
		for (const auto& entry : j.items())
			if (entry.value().is_array() && entry.value()[0].is_array())
				md[entry.key()] = entry.value();
		return md;
	}

	inline matrix_dict read_matrix_dict(const std::string& filename)
	{
		return read_matrix_dict(read_json(filename));
	}


	// Reads a map of <string, vector<double>> entries from json format
	inline vdict read_vector_dict(const json& j)
	{
		vdict vd;
		for (const auto& entry : j.items())
		{
			vd[entry.key()] = {};
			for (const auto& scalar : entry.value())
				vd[entry.key()].push_back(scalar);
		}
			
		return vd;
	}

	inline vdict read_vector_dict(const std::string& filename)
	{
		return read_vector_dict(read_json(filename));
	}

	inline std::string to_string_trail_zeros(int n, int width = 2)
	{
		std::ostringstream oss;
		oss.width(width);
		oss.fill('0');
		oss << n;
		return oss.str();
	}

	inline vec scale(const vec& vector, double factor)
	{
		vec scaled;
		for (double scalar : vector)
			scaled.push_back(scalar * factor);
		return scaled;
	}

	inline vdict scale(const vdict& vec_dict, double factor)
	{
		vdict scaled;
		for (const auto& k_v : vec_dict)
			scaled[k_v.first] = scale(k_v.second, factor);
		return scaled;
	}

	// Parses segments from the complete system-specifying json file j
	inline sdict parse_segments(const json& j)
	{
		json mocap{ read_json(par::dirs.at("mocap")) };
		double total_mass = mocap.at("mass");
		double length_scale = mocap.at("height").template get<double>() / REF_HEIGHT;

		sdict parsed_segs;
		const int size = static_cast<int>(j["segments"].size());

		std::set<std::string> segments_with_arrays;
		for (auto& entry : j["grf_arrays"].items())
			segments_with_arrays.insert(entry.key());

		int s_i = 0;
		for (auto& entry : j["segments"].items())
		{
			std::string seg_name = entry.key();
			auto seg_data = entry.value();
			double mass = seg_data["mass"].template get<double>() * total_mass;
			vec Jii = seg_data["Jii"];
			Jii = scale(Jii, total_mass);
			vdict x0 = seg_data["x0"];
			x0 = scale(x0, length_scale);
			vdict node_dict = seg_data["nodes"];
			node_dict = scale(node_dict, length_scale);

			std::map<std::string, body::Node> nodes;
			// Adding manually specified nodes
			for (auto const& key_val : node_dict)
			{
				std::string node_name = seg_name + "_" + key_val.first;
				body::Node node = body::Node(node_name, s_i, size, key_val.second);
				nodes.insert(std::make_pair(node_name, node));
			}

			// Adding center of mass node to every segment
			std::string node_name = seg_name + "_com";
			body::Node node = body::Node(node_name, s_i, size, { 0.0, 0.0, 0.0 });
			nodes.insert(std::make_pair(node_name, node));
			
			// Adding nodes declared as a grf-array, if specified
			if (segments_with_arrays.find(seg_name) != segments_with_arrays.end())
			{
				auto array_data = j["grf_arrays"][seg_name];
				vec o = array_data["o"];
				o = scale(o, length_scale);
				vec x = array_data["x"];
				x = scale(x, length_scale);
				vec y = array_data["y"];
				y = scale(y, length_scale);
				int nx = array_data["nx"];
				int ny = array_data["ny"];
				const auto& node_positions = body::rectangular_grid(o, x, y, nx, ny);
				std::string suffix = "-" + std::to_string(node_positions.size());
				for (int n = 0; n < node_positions.size(); ++n)
				{
					std::string id = to_string_trail_zeros(n, 2);
					std::string node_name = seg_name + "_grfarray" + id + suffix;
					body::Node node = body::Node(node_name, s_i, size, node_positions[n]);
					nodes.insert(std::make_pair(node_name, node));
				}
			}
			
			body::Segment s = body::Segment(s_i, seg_name, mass, Jii, x0, nodes);
			parsed_segs.insert(std::make_pair(seg_name, s));
			++s_i;
		}
		
		return parsed_segs;
	}

	// Parses the joint type from spring into enum (body::Joint::joint_type)
	// Reminder: cannot use cpp switches with std::string
	inline body::Joint::joint_type parse_joint_type(const std::string& type_s)
	{
		if (type_s == "spherical")
			return body::Joint::spherical;
		if (type_s == "universal")
			return body::Joint::universal;
		if (type_s == "revolute")
			return body::Joint::revolute;
		if (type_s == "normal")
			return body::Joint::normal;
		
		std::cerr << "Joint type " << type_s << " not recognized" << std::endl;
	}

	// Parses joints
	// Input:
	//	- joints (json): entry in the system specification file defining the
	//		joints in the system
	//	- segments (dict of Segments): The complete parsed segments of the system
	inline jdict parse_joints(const json& joints, sdict& segments)
	{
		jdict parsed_joints;
		int seg_count = static_cast<int>(segments.size());
		int u_index = 0;
		for (auto& entry : joints.items())
		{
			std::string j_name = entry.key();
			auto joint_data = entry.value();
			body::Joint::joint_type j_type = parse_joint_type(joint_data["j_type"]);
			
			std::string seg_i = joint_data["seg_i"];
			std::string node_i = seg_i + "_" + j_name;
			std::string seg_j = joint_data["seg_j"];
			std::string node_j = seg_j + "_" + j_name;
			
			std::pair<body::Node, body::Node> nodes {
				segments.at(seg_i).get_node(node_i),
				segments.at(seg_j).get_node(node_j)
			};
			vdict vecs = joint_data["vecs"];
			
			body::Joint joint = body::Joint(j_name, j_type, nodes, vecs, u_index);
			parsed_joints.insert(std::make_pair(j_name, joint));
			u_index += joint.dof;
		}

		return parsed_joints;
	}

	// Parses node locations from a json to nodelocs format (a vector of string,
	// string pairs).
	inline nodelocs parse_nodelocs(const json& j)
	{
		body::nodelocs nl;
		for (auto& loc_pair : j)
			nl.push_back(loc_pair);

		return nl;
	}

	// Finds the GRF nodes, both the individually specified in the "grf_nodes"
	// section of the json and the ones produced as a grfarray
	inline nodelocs find_grf_nodes(const json& j, const sdict& segments)
	{
		// Reading individual nodes
		nodelocs nl = parse_nodelocs(j);
		
		// Looking for array nodes inside segments
		for (const auto& s : segments)
		{
			for (const std::string& node_name : s.second.get_node_names())
			{
				int name_match = static_cast<int>(node_name.find("grfarray"));
				if (name_match != std::string::npos)
				{
					int tag_length = static_cast<int>(node_name.length()) - name_match;
					std::string clean_name = node_name.substr(name_match, tag_length);
					nl.push_back({s.first, clean_name});
				}
			}
		}

		return nl;
	}

	// Parses the input to create a body from the complete, system-specifying json file j
	inline body::body_input read_body(const json j)
	{
		sdict segments = parse_segments(j);

		return body::body_input{
			segments,
			parse_joints(j["joints"], segments),
			find_grf_nodes(j["grf_nodes"], segments),
			parse_nodelocs(j["periodic_nodes"]),
			parse_nodelocs(j["residuals"]),
		};
	}
	inline body::body_input read_body(const std::string& filename){return read_body(read_json(filename));}

	// Struct containing all relevant information from a Mocap file
	struct MocapData
	{
		double T;
		int N;
		matrix_dict markers;
		matrix_dict grf;

		// NOTE the json library has some suggested structures for from/to_json 
		// implementation. These allow for automatic casting between json and
		// structures. But a) the syntax is wanky equally lengthy and b) the
		// automatic conversions are more error prone and less readable than
		// simply calling the "manual" from/to methods
		static MocapData from_json(const json& j)
		{
			return {
				j["T"],
				j["N"],
				read_matrix_dict(j["markers"]),
				read_matrix_dict(j["grf"])
			};
		}

		static MocapData from_json(const std::string& s)
		{
			return from_json(read_json(s));
		}

		json to_json() const
		{
			json j;
			j["T"] = this->T;
			j["N"] = this->N;
			j["markers"] = this->markers;
			j["grf"] = this->grf;
			return j;
		}
	};

	inline std::ostream& operator<<(std::ostream& out, const MocapData& md)
	{
		out << "Markers:" << md.markers << "\n\n";
		out << "GRFs:" << md.grf << std::endl;
		return out;
	}

}// !namespace io

#endif // !IO_HELPER_HPP
