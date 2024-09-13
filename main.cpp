#include "params.h"
#include "nlp/problem.h"
#include "helpers/report.h"
#include "helpers/integrator.h"

int main()
{
	using namespace casadi;
	
	const DMDict solution = integrate::integrate_all();
	io::Report().load_data(solution).dump(report_save_dir);

	return 0;
}
