#include "params.h"
#include "nlp/problem.h"
#include "helpers/report.h"
#include "helpers/integrator.h"

int main()
{
	using namespace casadi;
	DMDict state = integrate::integrate_all();
	io::Report().load_data(state).dump(report_save_dir);
}
