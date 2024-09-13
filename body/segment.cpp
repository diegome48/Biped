#include "segment.h"

namespace body
{
	DMDict to_DMDict(const vdict& d_in);

	Segment::Segment(int index,
		std::string name,
		double mass,
		DM Jii,
		vdict x0,
		std::map<std::string, Node> nodes) :
		index(index),
		name(name),
		mass(mass),
		Jii(Jii),
		x0(to_DMDict(x0)),
		nodes(nodes) {};

	DM Segment::get_mass_matrix() const
	{
		DM Nii = { this->mass, this->mass, this->mass };
		DM Mii = vertcat(Nii, this->Jii);

		return diag(Mii);
	}

	DM Segment::get_inv_mass_matrix() const
	{
		DM M = this->get_mass_matrix();
		DM M_inv = DM(M.size1(), M.size2());

		for (int i = 0; i < M.size1(); ++i)
			M_inv(i, i) = 1.0 / M(i, i);

		return M_inv;
	}

	std::vector<std::string> Segment::get_node_names(bool prefixed) const
	{
		std::vector<std::string> names;
		std::string prefix = prefixed? this->name + "_" : "";
		for (const auto& node_entry : this->nodes)
			names.push_back(prefix + node_entry.first);
		return names;
	}

	DM Segment::get_q0() const
	{
		const DM& r = x0.at("r");
		const DM& p = x0.at("p");
		return vertcat(r, p);
	}

	DM Segment::get_v0() const
	{
		const DM& rdot = x0.at("rdot");
		const DM& w = x0.at("w");
		return vertcat(rdot, w);
	}

	std::ostream& operator<<(std::ostream& out, const Segment& s)
	{
		out << "Segment: " << s.get_name();
		out << "\n\tid: " << s.index;
		out << "\n\tnodes: " << s.nodes;
		return out;
	}

	DMDict to_DMDict(const vdict& d_in)
	{
		DMDict d_out;

		for (auto const& pair : d_in)
			d_out.insert(pair);

		return d_out;
	}

}