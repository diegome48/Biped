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

	// Struct to hold vectors with a fixed origin
	struct Vector
	{
		DM axis;
		DM origin = {0.0, 0.0, 0.0};

		json to_json() const
		{
			json j;
			j["axis"] = this->axis.get_elements();
			j["origin"] = this->origin.get_elements();
			return j;
		}
	};

	// Struct to hold a vector time series, including vector origin
	struct FixedVectorTS
	{
		DM axis;
		DM origin = { };

		json to_json() const
		{
			json j;
			j["axis"] = this->axis.get_elements();
			j["origin"] = this->origin.get_elements();
			return j;
		}
	};
	
	std::ostream& operator<<(std::ostream& out, const Vector& v);

	// Dictionary containing multiple series of Vector objects
	using v_series_dict = std::map<std::string, std::vector<Vector>>;

	// Dictionary containing multiple Vector-series dictionaries
	using compendium = std::map<std::string, v_series_dict>;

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

