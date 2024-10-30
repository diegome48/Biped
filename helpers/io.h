#ifndef IO_HELPER_HPP
#define IO_HELPER_HPP

#include "body/body.h"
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
	using body::jdict;
	using body::nodelocs;
	using matrix_dict = std::map<std::string, std::vector<std::vector<double>>>;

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
	inline body::vdict read_vector_dict(const json& j)
	{
		body::vdict vd;
		for (const auto& entry : j.items())
		{
			vd[entry.key()] = {};
			for (const auto& scalar : entry.value())
				vd[entry.key()].push_back(scalar);
		}
			
		return vd;
	}

	inline body::vdict read_vector_dict(const std::string& filename)
	{
		return read_vector_dict(read_json(filename));
	}

	// Parses segments from the complete system-specifying json file j
	inline sdict parse_segments(const json& j)
	{
		sdict parsed_segs;
		const int size = static_cast<int>(j["segments"].size());

		int i = 0;
		for (auto& entry : j["segments"].items())
		{
			std::string seg_name = entry.key();
			auto seg_data = entry.value();
			double mass = seg_data["mass"];
			std::vector<double> Jii = seg_data["Jii"];
			body::vdict x0 = seg_data["x0"];
			body::vdict node_dict = seg_data["nodes"];

			std::map<std::string, body::Node> nodes;
			for (auto const& key_val : node_dict)
			{
				std::string node_name = seg_name + "_" + key_val.first;
				body::Node node = body::Node(node_name, i, size, key_val.second);
				nodes.insert(std::make_pair(node_name, node));
			}
			
			// Adding center of mass node to every segment
			std::string node_name = seg_name + "_com";
			body::Node node = body::Node(node_name, i, size, { 0.0, 0.0, 0.0 });
			nodes.insert(std::make_pair(node_name, node));
			
			body::Segment s = body::Segment(i++, seg_name, mass, Jii, x0, nodes);
			parsed_segs.insert(std::make_pair(seg_name, s));
		}
		
		return parsed_segs;
	}

	// Parses the joint type from spring into enum (body::Joint::joint_type)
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
	inline jdict parse_joints(const json& joints, const sdict segments)
	{
		jdict parsed_joints;
		int seg_count = static_cast<int>(segments.size());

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
			body::vdict vecs = joint_data["vecs"];
			
			parsed_joints.insert(
				std::make_pair(j_name, body::Joint(j_name, j_type, nodes, vecs))
			);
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

	// Parses joints from the complete system-specifying json file j
	inline body::body_input read_body(const std::string& filename)
	{
		
		json j = read_json(filename);
		sdict segments = parse_segments(j);

		return body::body_input{
			segments,
			parse_joints(j["joints"], segments),
			parse_nodelocs(j["grf_nodes"]),
			parse_nodelocs(j["periodic_nodes"]),
			parse_nodelocs(j["residuals"]),
			j["split_grf"]
		};
	}

	// Extracts a time vector stored in a json file (trajectory file).
	// The entry must have a string key "t" and be expressed as a list of 
	// numerics
	inline std::vector<double> time(const std::string& trajectory_file)
	{
		return read_json(trajectory_file)["t"];
	}

	struct MocapData
	{
		double T;
		int N;
		matrix_dict markers;
		matrix_dict grf;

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
