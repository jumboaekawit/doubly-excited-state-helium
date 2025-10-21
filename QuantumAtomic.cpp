//
// Created by Jumbo on 3/5/2561.
//

#include "QuantumAtomic.h"
#include <cmath>
#include <gsl/gsl_sf_coupling.h>
#include "MyFunction.h"
#include "integrate.h"
#include <boost/math/special_functions/laguerre.hpp>

double CGC(int l1, int m1, int l2, int m2, int L, int M) {
	if (Abs(m1) > l1 || Abs(m2) > l2 || Abs(M) > L)
		return 0.;
	else
		return PlusMinus(l1-l2+M) * sqrt(2*L+1) * gsl_sf_coupling_3j(2*l1,2*l2,2*L,2*m1,2*m2,-2*M);
}

double Gaunt(const AngNum la, const AngZNum ma, const AngNum lb, const AngZNum mb, const AngNum lc, const AngZNum mc) {
//	std::cout << la << '\t' << ma << '\t' << lb << '\t' << mb << '\t' << lc << '\t' << mc << std::endl;
//	return 1.;
	return sqrt((2*la+1)*(2*lb+1)*(2*lc+1)/(4*M_PI))
	       * gsl_sf_coupling_3j (2*la, 2*lb, 2*lc, 0, 0, 0) * gsl_sf_coupling_3j (2*la, 2*lb, 2*lc, 2*ma, 2*mb, 2*mc);
//	gsl_set_error_handler_off();
//	gsl_sf_result result;
//	double ReturnVal;
//	if (gsl_sf_coupling_6j_e(2*la, 2*lb, 2*lc, 2*ma, 2*mb, 2*mc, &result))
//		ReturnVal = 0;
//	else
//		ReturnVal = sqrt((2*la+1)*(2*lb+1)*(2*lc)/(4*M_PI)) * result.val;
//	gsl_set_error_handler(NULL);
//	return ReturnVal;
}

double MultipoleMatrixElelement(PrincipalQN na, AngNum la, PrincipalQN nb, AngNum lb, AngNum lpole, unsigned Z) {
	//	check if l < n
	if (la >= na) {
//		std::cout << "la >= na" << std::endl;
		return 0.;
	}
	if (lb >= nb) {
//		std::cout << "lb >= nb" << std::endl;
		return 0.;
	}
	const unsigned nPoint = 100;


	double f( 2./na/na*sqrt(FracFact(na-la-1, na+la)) );
	f *= 2./nb/nb*sqrt(FracFact(nb-lb-1,nb+lb));
	f *= na*nb/double(na+nb); //for integrating along r*(1/na+1/nb)

//	integrate radial part
	double x[nPoint];
	double w[nPoint];
	GLaQGetWX(nPoint,w,x);
	double RInt=0.;
	for (unsigned int i = 0; i < nPoint; ++i) {
		double r=x[i]*na*nb/(na+nb);
		double rho1=2.*x[i]*nb/(na+nb);
		double rho2=2.*x[i]*na/(na+nb);

//		double rho1=2.*r/na;
//		double rho2=2.*r/nb;
		double PowRho1(1.), PowRho2(1.), Powr(1.);
		for (unsigned int j = 0; j < la; ++j)
			PowRho1 *= rho1;
		for (unsigned int j = 0; j < lb; ++j)
			PowRho2 *= rho2;
		for (AngNum j = 0; j < lpole; ++j)
			Powr *= r/Z;

		RInt += w[i] * r*r*Powr * PowRho1*PowRho2 * boost::math::laguerre(na-la-1,2*la+1,rho1) * boost::math::laguerre(nb-lb-1,2*lb+1,rho2);
//		RInt += w[i] * r*r*Powr * pow(rho1,la)*pow(rho2,lb) * Assoc_Laguerre_IntIndex(na-la-1,2*la+1,rho1) * Assoc_Laguerre_IntIndex(nb-lb-1,2*lb+1,rho2);
	}
//	delete[] x,w;
	return RInt * f;
}