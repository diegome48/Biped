#ifndef REPORT_H
#define REPORT_H

#include <map>
#include <vector>
#include <string>
#include <memory>
#include <utility>

#include <casadi/casadi.hpp>
#include <nlohmann/json.hpp>

#include "body/params.h"
#include "helpers/io.h"
#include "body/node.h"

namespace io
{
	using namespace casadi;
	using json = nlohmann::json;

	// Copies casadi DM matrix into a vector of double-vectors
	inline std::vector<std::vector<double>> to_vec(const DM& dm)
	{
		std::vector<std::vector<double>> vec;
		for (int col = 0; col < dm.size2(); ++col)
			vec.push_back(dm(Slice(), col).get_elements());
		return vec;
	}

	// Struct to hold a vector time series, including vector origin
	struct FixedVectorTS
	{
		DM axis;
		DM origin = { };

		json to_json() const
		{
			json j;
			j["axis"] = to_vec(this->axis);
			j["origin"] = to_vec(this->origin);
			return j;
		}
	};
	
	inline std::ostream& operator<<(std::ostream& out, const FixedVectorTS& v)
	{
		out << "FixedVectorTS{ axis: " << v.axis << ", origin: " << v.origin;
		out << " }" << std::endl;
		return out;
	}

	// Dictionary containing multiple series of Vector objects
	using vec_ts_dict = std::map<std::string, FixedVectorTS>;

	// Dictionary containing multiple Vector-series dictionaries
	using compendium = std::map<std::string, vec_ts_dict>;

	// Class to process variables into meaningful variables and save them
	class Report
	{
	private:
		compendium data;

		// Builds a json object containing all forces and moments available
		// If include_mocap is true, then a copy of the Mocap data is included
		json build_json(bool include_mocap = true) const;
		std::map<std::string, double> get_params() const;

	public:
		// Loads and processes the data in vars. vars must contain at least
		// the state matrix X.
		Report& load_data(const DMDict& vars);

		// Saves all loaded data into file_destination and frees their space
		void dump(const std::string& file_destination = par::dirs.at("report"));
	};
}

#endif // !REPORT_H

