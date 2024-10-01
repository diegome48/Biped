#include "nlp/problem.h"
#include "helpers/io.h"
#include "settings.h"

int main()
{
	using io::MocapData;
	MocapData md{ MocapData::from_json(par::dirs.at("mocap"))};
	nlp::MocapDataTracker tracker{ md };
	tracker.solve();
}