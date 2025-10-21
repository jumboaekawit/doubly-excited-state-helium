#include <iostream>
#include <cmath>
#include <valarray>
#include <chrono>
#include <sstream>
#include <string>
#include <cmath>

#include "Helium.h"
#include "integrate.h"
#include "MyFunction.h"
#include "Phi.h"
#include "PhiFar.h"

#include <omp.h>
#include <fstream>
#include <string>

using std::to_string;

#include <boost/math/special_functions/spherical_harmonic.hpp>
#include <boost/math/special_functions/factorials.hpp>
#include <gsl/gsl_sf_coulomb.h>
#include <gsl/gsl_errno.h>

#define EIGEN_USE_MKL_ALL
#include <eigen3/Eigen/Dense>
//#define EIGEN_DONT_PARALLELIZE
#define EIGEN_NO_DEBUG
#define EIGEN_MAX_CPP_VER 17
#define EIGEN_INITIALIZE_MATRICES_BY_NAN
//#define EIGEN_DEFAULT_DENSE_INDEX_TYPE std::size_t

#define  Max_n 10
using namespace Eigen;

//#define IntegrateSinSin(m, n) (m==n ? 0.125*M_PI : ((m+n)%2!=0 ? 0.25*(PlusMinus((n-m-1)/2)/double(n-m) - PlusMinus((n+m-1)/2)/double(n+m)) : 0))

std::string GenFileName(std::string && prefix, AngNum Spin, AngNum L, AngNum max_l1, AngNum max_k, unsigned Part, std::string && suffix) {
	std::stringstream ssFileName;
	ssFileName << prefix << Spin << '_' << L << '_' << max_l1 << '_' << max_k << '_' << Part << suffix;
	return ssFileName.str();
}

double DotNearAndFar(std::vector<State> &StateNear, VectorXd &&EigVecNear, std::vector<StateHlike> &StateFar, VectorXd &&EigVecFar, AngNum S, AngNum L, double R) {
//	std::cout << "DorNearAndFar() :" << std::endl;
//	std::cout << "\tR = " << R << std::endl;
//	std::cout << "number of near state = " << StateNear.size() << std::endl;
//	std::cout << "number of far state = " << StateFar.size() << std::endl;

	//	const unsigned nAlpha(1000);
	double sum(0.);
	gsl_set_error_handler_off();
	gsl_sf_result result;

	//	unconstrain eigenvector
	std::size_t nNear(StateNear.size());
/*	VectorXd M01(VectorXd::Zero(nNear));
	for(std::size_t i = 0; i < nNear; ++i)
		M01(i) = (StateNear[i].l2 < StateNear[i].l1 ? sqrt2 : 1);

	MatrixXd EigVecNearNew = M01.asDiagonal()*EigVecNear;
	EigVecNearNew.colwise().normalize();
	EigVecNearNew = M01.cwiseInverse().asDiagonal()*EigVecNearNew;*/

	for(unsigned iFar = 0; iFar < StateFar.size(); ++iFar) {
		PrincipalQN n(StateFar[iFar].n);
		AngNum l1Far(StateFar[iFar].l1);
		AngNum l2Far(StateFar[iFar].l2);
		for(unsigned iNear = 0; iNear < nNear; ++iNear) {
			AngNum l1Near(StateNear[iNear].l1);
			AngNum l2Near(StateNear[iNear].l2);
			FreqNum k(StateNear[iNear].k);
//			std::cout << l1Near << " vs " << l1Far << std::endl;
//			std::cout << l2Near << " vs " << l2Far << std::endl;
			if(l1Near == l1Far && l2Near == l2Far) { //orthogonality
				//integration over alpha
				double mul = (l1Near == l2Near ? 1. : std::sqrt(0.5));
				for (unsigned iAlpha = 0; iAlpha < nAlpha; ++iAlpha) {
					double rho = R*M_PI_4*(double)iAlpha/(double)nAlpha;
					if (gsl_sf_hydrogenicR_e(n, l2Far, Z_He, rho, &result) == 0) //check if underflow
						sum += mul*EigVecFar(iFar)*rho*result.val * EigVecNear(iNear)*boost::math::sin_pi(double(iAlpha*k)/double(2*nAlpha));
				}
			}
			else if(l1Near == l2Far && l2Near == l1Far) {
				int PM(PlusMinusDiff(1 + S + l1Near + l2Near + k, L));
				for (unsigned iAlpha = 0; iAlpha < nAlpha; ++iAlpha) {
					double rho = R*M_PI_4*(double)iAlpha/(double)nAlpha;
					if (gsl_sf_hydrogenicR_e(n, l2Far, Z_He, rho, &result) == 0) //check if underflow
						sum += std::sqrt(0.5)*EigVecFar(iFar)*rho*result.val * PM * EigVecNear(iNear)*boost::math::sin_pi(double(iAlpha*k)/double(2*nAlpha));
				}
			}
		}
	}
//	gsl_set_error_handler(nullptr);
//	std::cout << "sum = " << sum << std::endl;
	// Sum * Hydrogenic normalization factor * sine normalization factor  * Grid size
	return sum* std::sqrt(R) * std::sqrt(8./M_PI) * (M_PI_4/(double)nAlpha);
}

/*double REff(PrincipalQN n, double epsilon) {
	double R(n*n*1e6);

	for(unsigned i = 0; i < 1000; ++i)
		R=n/M_PI_4/double(Z_He)*(n*log(2)-log(epsilon)-1.5*log(n)-log(boost::math::factorial<double>(n-1)) + n*log(R*Z_He) +0.5*log(R) + n*log(M_PI_4/n));
//		R=n/M_PI_4*(n*log(2)-log(epsilon)-1.5*log(n)-log(boost::math::factorial<double>(n-1)) + (0.5+n)*log(R) + n*log(M_PI_4/n));
	return R;
}*/

double REff(PrincipalQN n, double tolerance) {
	gsl_set_error_handler_off();
	gsl_sf_result result={0.,0.};
//	unsigned step(1000);
	double dr(1e-1);
	double rmax(0.);
	for(AngNum l = 0; l < n; ++l) {
		double r(n*n*1e2);
		while (gsl_sf_hydrogenicR_e(n, l, Z_He, r*M_PI_4, &result) != 0 || std::fabs(result.val*std::sqrt(r)*r*M_PI_4)*sqrt(r) < tolerance) //first condition is to check underflowing
			r-=dr;
		if(r > rmax)
			rmax = r;
//		std::cout << gsl_sf_hydrogenicR(n, l, Z_He, r*M_PI_4)*std::sqrt(r)*r*M_PI_4 << std::endl;
	}
	return rmax;
}


int main(int argc, char* argv[])
{
//	initParallel();//for using Eigen in parallel applications
	std::stringstream strValue;
//	strValue << argv[1] << ' ' << argv[2] << ' ' << argv[3] << ' ' << argv[4] << ' ' << argv[5];
	strValue << argv[1] << ' ' << argv[2] << ' ' << argv[3] << ' ' << argv[4];
	AngNum Spin, L, max_l1;
	FreqNum max_k;
//	unsigned Part;
//	strValue >> Spin >> L >> max_l1 >> max_k >> Part;
	strValue >> Spin >> L >> max_l1 >> max_k;
	std::cout << "Spin : " << Spin << std::endl;
	std::cout << "Total angular momentum (L) : " << L << std::endl;
	std::cout << "Max L : " << max_l1 << std::endl;
	std::cout << "Max K : " << max_k << std::endl;
//	std::cout << "Tile part : " << Part << std::endl;


//  define spin, total angular momentum, max l1 and max k
//	AngNum Spin(0), L(0), max_l1(7), max_k(200);
//	unsigned Part(0);

// create channel wavefunction objects
//	Phi MyPhiPart0(Spin, L, max_l1, max_k, 0);
//	Phi MyPhiPart1(Spin, L, max_l1, max_k, 1);

//	std::size_t muPair[MyPhiPart0.nState + MyPhiPart1.nState][2];
//	std::ofstream PairOut;
	std::string dir(std::to_string(Spin)+'_'+std::to_string(L)+'_'+std::to_string(max_l1)+'_'+std::to_string(max_k)+'/');
	for(PrincipalQN n = 1; n <= Max_n; ++n) {

		PhiFar MyPhiFar(n, L);
		MyPhiFar.PrintEigenvalues(dir + "eigFar/" + std::to_string(L) + '_' + std::to_string(n) + ".txt");
		MyPhiFar.PrintHamiltonian(dir + "eigFar/Ham/" + std::to_string(L) + '_' + std::to_string(n) + ".txt");

		/*PairOut.open(dir + "pair match/" + "pm_" + std::to_string(L) + '_' + std::to_string(n) + ".txt");
		PairOut << "muFar\tmu\tPart\tDotMax" << std::endl;
		//determine R, then calculate eigenvalues/eigenvectors
		double R(REff(n, 1e-3));
		VectorXd eigval = MyPhiPart0.Energies(R), eigvalP1 = MyPhiPart1.Energies(R);
		MatrixXd eigvec = MyPhiPart0.Eigenvectors(R), eigvecP1 = MyPhiPart1.Eigenvectors(R);

		VectorXd eigvalFar = MyPhiFar.Energies(R);
		MatrixXd eigvecFar = MyPhiFar.Eigenvectors(R);
		for(std::size_t muFar = 0; muFar < MyPhiFar.nState; ++muFar) {
			double DotMax(0);
			std::size_t muDotMax;
			unsigned PartDotMax;
			#pragma omp parallel for schedule(dynamic)
			for(std::size_t mu = 0; mu < MyPhiPart0.nState; ++mu) { //for part 0
				//check energy difference, skip if too much
				if(Diff(eigvalFar(muFar),eigval(mu)) > 1./double(n*n))
					continue;
//				std::cout << n << ',' << muFar << ',' << mu << std::endl;
				double Dot = std::fabs( DotNearAndFar(MyPhiPart0.ArrayState, eigvec.col(mu), MyPhiFar.ArrayState, eigvecFar.col(muFar), Spin, L, R) );
				if(Dot > DotMax) {
					#pragma omp critical
					if(Dot > DotMax) {
						DotMax = Dot;
						muDotMax = mu;
						PartDotMax = 0;
					}
				}
			}

			#pragma omp parallel for schedule(dynamic)
			for(std::size_t mu = 0; mu < MyPhiPart1.nState; ++mu) { //for part 1
				//check energy difference, skip if too much
				if(Diff(eigvalFar(muFar),eigvalP1(mu)) > 1./double(n*n))
					continue;
//				std::cout << n << ',' << muFar << ',' << mu << std::endl;
				double Dot = std::fabs( DotNearAndFar(MyPhiPart1.ArrayState, eigvecP1.col(mu), MyPhiFar.ArrayState, eigvecFar.col(muFar), Spin, L, R) );
				if(Dot > DotMax) {
					#pragma omp critical
					if(Dot > DotMax) {
						DotMax = Dot;
						muDotMax = mu;
						PartDotMax = 1;
					}
				}
			}

			PairOut << muFar << '\t' << muDotMax << '\t' << PartDotMax << '\t' << DotMax << std::endl;

			// merge and smoothen

			// find
		}
		PairOut.close();*/
	}

	return 0;
}