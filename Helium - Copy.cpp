//
// Created by Jumbo on 17/1/2561.
//

#include <cmath>
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_errno.h> //GSL error handler
#include <boost/math/special_functions/laguerre.hpp>
#include <omp.h>
#include "SinSinSecTanPlusSinSinCscCot.h"
#include "Helium.h"
#include <fstream>
#include <string>
#include <sys/stat.h>
#include <ctime>
#include "MyFunction.h"
//#include "CGCTable.h"

#define ClebschGordan(l1, l2, m1, m2, L, M) (Abs(m1) > (l1) || Abs(m2) > (l2) || Abs(M) > (L) ? 0. : PlusMinus(l1-l2+M)*sqrt(2*L+1)*gsl_sf_coupling_3j(2*(l1),2*(l2),2*(L),2*(m1),2*(m2),-2*(M)))

double CGC(int l1, int m1, int l2, int m2, int L, int M) {
	if (Abs(m1) > l1 || Abs(m2) > l2 || Abs(M) > L)
		return 0.;
	return PlusMinus(l1-l2+M)
	       *sqrt(double(2*L+1))
	       *gsl_sf_coupling_3j(2*l1,2*l2,2*L,2*m1,2*m2,-2*M);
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

double IntegrateSinSinOverCosP2(const FreqNum m, const FreqNum n)
{
	return PlusMinusDiff(m,n)*Min(m,n)*M_PI;
}

double IntegrateSinSinOverSinP2(const FreqNum m, const FreqNum n)
{
	return Min(m,n)*M_PI;
}

double IntegrateSinSinCos(const FreqNum m, const FreqNum n)
{
	double sum = 0.;
	for (int i = Diff(m,n)+1; i <= m + n; ++i)
		sum += 1./(2*i-1);
	return PlusMinusDiff(m,n)*sum;
}

double IntegrateSinSinSin(const FreqNum m, const FreqNum n)
{
	double sum = 0.;
	for (int i = Diff(m,n)+1; i <= m + n; ++i)
		sum += 1./(2*i-1);
	return sum;
}

double IntegrateSinSinOverCosSin(const FreqNum m, const FreqNum n) {
	if ((m - n)%2==0) {
		double sum = 0;
		for (FreqNum i = Diff(m,n)+1; i <= m + n; ++i)
			sum += 2./(2*i-1);
		return sum;
	} else
		return 0;
}

//-4k -2Z/sin^2 - 2Z/cos^2
double MatPart1(const State &rowState, const State &colState) {
	const FreqNum &rowk = rowState.k;
	const AngNum &rowl1 = rowState.l1, &rowl2 = rowState.l2;
	const FreqNum &colk = colState.k;
	const AngNum &coll1 = colState.l1, &coll2 = colState.l2;
	double sum = 0.;
	if (rowk == colk && rowl1 == coll1 && rowl2 == coll2) //-\pi k^2
		sum -= M_PI*rowk*rowk;
	if (rowl1 == coll1 && rowl2 == coll2)
		sum -= (PlusMinusDiff(rowk,colk)*rowl1*(rowl1+1) + rowl2*(rowl2+1))*Min(rowk, colk)*M_PI;//-L_1^2/cos^2 - L_2^2/sin^2
	return sum;
}

double IntegrateYYCYY(const State &rowState, const State &colState, const AngZNum rowm1, const AngZNum rowm2,
                      const AngZNum colm1, const AngZNum colm2) {
	const FreqNum rowk = rowState.k;
	const AngNum rowl1 = rowState.l1, &rowl2 = rowState.l2;
	const FreqNum colk = colState.k;
	const AngNum coll1 = colState.l1, &coll2 = colState.l2;

	// C_{l1,l2,l'1,l'2}(\alpha)
	double C = 0.;
	for (AngNum l = Max(Diff(rowl1,coll1),Diff(rowl2,coll2)); l < Min(rowl1+coll1,rowl2+coll2); ++l) {
		double SumLoopm = 0.;
		for (AngZNum m = -l; m <= l; ++m)
			SumLoopm += PlusMinus(rowm1)*Gaunt(rowl1,-rowm1, l, m, coll1, colm1) * PlusMinus(rowm2+m)*Gaunt(rowl2, -rowm2, l, -m, coll2, colm2);
		C -= 4*M_PI/(2*l+1) * IntegrateSinSinSecTan(rowk, colk, l) * SumLoopm;
	}
	C *= 2;
	if (rowl1 == coll1 && rowm1 == colm1 && rowl2 == coll2 && rowm2 == colm2)
		C += 2*Z_He*IntegrateSinSinOverCosSin(rowk, colk);
	return C;
}

double CGCIntegrateYYCYY(const State &rowState, const State &colState, const AngNum L, bool Exchange, AngZNum M) {
	const FreqNum rowk = rowState.k;
	const AngNum rowl1 = rowState.l1, rowl2 = rowState.l2;
	const FreqNum colk = colState.k;
	const AngNum coll1 = (Exchange ? colState.l2 : colState.l1), coll2 =  (Exchange ? colState.l1 : colState.l2); //**

	double sum = 0;
	for (AngZNum rowm1 = -rowl1; rowm1 <= rowl1; ++rowm1) {//row m1 loop
		AngZNum rowm2 = M - rowm1;
		for (AngZNum colm1 = -coll1; colm1 <= coll1; ++colm1) {//column m1 loop
			AngZNum colm2 = M - colm1;
			//begin calculating multipole expansion
			double C = 0.;
			for (AngNum l = Max(Diff(rowl1, coll1), Diff(rowl2, coll2)); l <= Min(rowl1+coll1,rowl2+coll2); ++l) {//l loop pf multipole expansion
				double SumPMGG = 0.;
				for (AngZNum m = -l; m <= l; ++m) {//m loop of multipole expansion
					SumPMGG += PlusMinus(m + M) * Gaunt(rowl1,-rowm1, l, m, coll1, colm1) * Gaunt(rowl2, -rowm2, l, -m, coll2, colm2);
				}
				C -= 4*M_PI/(2*l+1) * IntegrateSinSinSecTan(rowk, colk, l) * SumPMGG; // 2* comes from IntegrateSinSinSecTan = IntegrateSinSinCscCot
			}
			C *= 2;
			//end calculating multipole expansion

			//multiply clebsch gordan coefficient
			sum += CGC(rowl1, rowm1, rowl2, rowm2, L, M)
			       * CGC(coll1, colm1, coll2, colm2, L, M)
			       * C;
		}
	}
	//calculate 2Z/sin + 2Z/cos

	if ((rowl1 == coll1) && (rowl2 == coll2))
		sum += 2*Z_He*IntegrateSinSinOverCosSin(rowk, colk);
	return sum;
}

double MultipoleMatrixElelement(PrincipalQN na, AngNum la, PrincipalQN nb, AngNum lb, AngNum lpole) {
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


	double f = 2./na/na*sqrt(FracFact(na-la-1, na+la));
	f *= 2./nb/nb*sqrt(FracFact(nb-lb-1,nb+lb));
	f *= na*nb/double(na+nb); //for integrating along r*(1/na+1/nb)

//	integrate radial part
	auto *x = new double[nPoint];
	auto *w = new double[nPoint];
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
			Powr *= r/Z_He;

		RInt += w[i] * r*r*Powr * PowRho1*PowRho2 * boost::math::laguerre(na-la-1,2*la+1,rho1) * boost::math::laguerre(nb-lb-1,2*lb+1,rho2);
//		RInt += w[i] * r*r*Powr * pow(rho1,la)*pow(rho2,lb) * Assoc_Laguerre_IntIndex(na-la-1,2*la+1,rho1) * Assoc_Laguerre_IntIndex(nb-lb-1,2*lb+1,rho2);
	}
	delete[] x,w;
	return RInt * f;
}

void HamiltonianNearMatrix(mat &M1, mat &CMatrix, const std::valarray<State> &ArrayState, AngNum Spin, AngNum L) {
	std::size_t nState = ArrayState.size();
	M1.resize(nState, nState), CMatrix.resize(nState, nState);
//	time_t t = time(0);
	#pragma omp parallel for schedule(guided)
	for (std::size_t row = 0; row < nState; ++row)
		for (std::size_t col = 0; col <= row; ++col) {
			M1.at(row,col) = MatPart1(ArrayState[row], ArrayState[col]);
			CMatrix.at(row,col) = CGCIntegrateYYCYY(ArrayState[row], ArrayState[col], L);
			if (ArrayState[col].l1 != ArrayState[col].l2)
				CMatrix.at(row,col) -= PlusMinus(ArrayState[col].k + Spin + ArrayState[col].l1 + ArrayState[col].l2 - L)*CGCIntegrateYYCYY(ArrayState[row],ArrayState[col], L, true);

		}
	M1 = symmatl(M1);
	CMatrix = symmatl(CMatrix);
}

void PrintMatrixToCSV(const mat& Mat, std::string &&filename) {
	std::ofstream MatOut(filename);
	for (unsigned row = 0; row < Mat.n_rows; ++row){
		for (unsigned col = 0; col < Mat.n_cols; ++col)
			MatOut << Mat.at(row,col) << ',';
		MatOut << std::endl;
	}
	MatOut.close();
}

bool fileExists(const std::string& filename)
{
	struct stat buf;
	return stat(filename.c_str(), &buf) != -1;
}

void EigenValueTable(AngNum Spin, AngNum L, AngNum max_l1, FreqNum MaxK, double R0, double dR, unsigned nGrid) {

	std::stringstream strConsoleIn;
	strConsoleIn << Spin << '_' << L << '_' << max_l1 << '_' << MaxK << '_' << R0 << '_' << dR << '_' << nGrid << ".csv";
	
	if(fileExists(strConsoleIn.str())) {
		std::cout << "file " << strConsoleIn.str() << " already exists. Skipping calculation" << std::endl;
	}
	else {
		std::ofstream EigOut(strConsoleIn.str());
		
		std::cout << "Spin : " << Spin << '\n' << "Total angular momentum (L) : " << L << '\n' << "Max l1 : " << max_l1 << '\n' << "Max K : " << MaxK << std::endl;
		std::cout << "Results will be written into file named " << strConsoleIn.str() << std::endl;
		unsigned nState = 0;
		for (AngNum l1 = 0; l1 <= max_l1; ++l1)
			for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2)
				for (FreqNum k = 1; k <= MaxK; ++k)
					if (l1 == l2) {
						if ((k+Spin-L)%2 != 0)
							++nState;
					} else
						++nState;
		
		std::cout << nState << " states" << std::endl;
		std::cout << "Generating states...";
		std::valarray<State> ArrayState(nState);
		nState = 0;
		for (AngNum l1 = 0; l1 <= max_l1; ++l1)
			for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2)
				for (FreqNum k = 1; k <= MaxK; ++k)
					if (l1 == l2) {
						if ((k+Spin-L)%2 != 0) {
//						std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
							ArrayState[nState++] = {k, l1, l2};
						}
					} else {
//					std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
						ArrayState[nState++] = {k,l1,l2};
					}
		std::cout << "done" << std::endl;
		std::cout << nState << " states" << std::endl;
		
		std::cout << "Calculating matrices...";

		mat M1, CMatrix;
		std::chrono::high_resolution_clock::time_point tic = std::chrono::high_resolution_clock::now();
		HamiltonianNearMatrix(M1, CMatrix, ArrayState, Spin, L);
		std::chrono::duration<double> toc = std::chrono::high_resolution_clock::now() - tic;
		std::cout << "done..." << toc.count() << " seconds" << std::endl;

		//delete states
		ArrayState.resize(0);

		// multiply all by 4/M_PI
		M1 *= 4/M_PI;
		CMatrix *= 4/M_PI;

		std::cout << "calculating eigenvalues...";
		tic = std::chrono::high_resolution_clock::now();

//		EigOut << R0 << ',' << R0 + dR*(nGrid-1) << ',' << nGrid << std::endl;

		vec eigenvalue;
		mat eigenvector;
		double R = R0;
		for (unsigned i = 0; i < nGrid; ++i) {
			EigOut << R << ',';
			eig_sym(eigenvalue, eigenvector, M1+R*CMatrix);
			for (size_t j = eigenvalue.n_rows-1; j < eigenvalue.n_rows; --j) {
				EigOut << -eigenvalue.at(j)/R/R << ',';
			}
			EigOut << std::endl;
			R += dR;
		}
		toc = std::chrono::high_resolution_clock::now() - tic;
		std::cout << "done..." << toc.count() << " seconds" << std::endl;
		EigOut.close();
	}
}

void HamiltonianToFile(AngNum Spin, AngNum L, AngNum max_l1, FreqNum MaxK) {

	std::stringstream strConsoleH0In, strConsoleCIn;
	strConsoleH0In << Spin << '_' << L << '_' << max_l1 << '_' << MaxK << "_H0.csv";
	strConsoleCIn << Spin << '_' << L << '_' << max_l1 << '_' << MaxK << '_' << "C.csv";

	if(fileExists(strConsoleH0In.str())) {
		std::cout << "file " << strConsoleH0In.str() << " already exists. Skipping calculation" << std::endl;
	}
	else {
		std::ofstream H0Out(strConsoleH0In.str());

		std::cout << "Spin : " << Spin << '\n' << "Total angular momentum (L) : " << L << '\n' << "Max l1 : " << max_l1 << '\n' << "Max K : " << MaxK << std::endl;
		std::cout << "Results will be written into file named " << strConsoleH0In.str() << std::endl;
		unsigned nState = 0;
		for (AngNum l1 = 0; l1 <= max_l1; ++l1)
			for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2)
				for (FreqNum k = 1; k <= MaxK; ++k)
					if (l1 == l2) {
						if ((k+Spin-L)%2 != 0)
							++nState;
					} else
						++nState;

		std::cout << nState << " states" << std::endl;
		std::cout << "Generating states...";
		std::valarray<State> ArrayState(nState);
		nState = 0;
		for (AngNum l1 = 0; l1 <= max_l1; ++l1)
			for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2)
				for (FreqNum k = 1; k <= MaxK; ++k)
					if (l1 == l2) {
						if ((k+Spin-L)%2 != 0) {
//						std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
							ArrayState[nState++] = {k, l1, l2};
						}
					} else {
//					std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
						ArrayState[nState++] = {k,l1,l2};
					}
		std::cout << "done" << std::endl;
		std::cout << nState << " states" << std::endl;

		std::cout << "Calculating H0 matrix elements...";
		std::chrono::high_resolution_clock::time_point tic = std::chrono::high_resolution_clock::now();

		// multiply all by 4/M_PI
		for (unsigned row = 0; row < nState; ++row) {
			for (unsigned col = 0; col < nState-1; ++col) {
				H0Out << MatPart1(ArrayState[row], ArrayState[col])*4/M_PI << ',';
			}
			H0Out << MatPart1(ArrayState[row], ArrayState[nState-1])*4/M_PI << std::endl;
		}

		std::chrono::duration<double> toc = std::chrono::high_resolution_clock::now() - tic;
		std::cout << "done..." << toc.count() << " seconds" << std::endl;
		H0Out.close();
	}

	if(fileExists(strConsoleCIn.str())) {
		std::cout << "file " << strConsoleCIn.str() << " already exists. Skipping calculation" << std::endl;
	}
	else {
		std::ofstream COut(strConsoleCIn.str());

		std::cout << "Spin : " << Spin << '\n' << "Total angular momentum (L) : " << L << '\n' << "Max l1 : " << max_l1 << '\n' << "Max K : " << MaxK << std::endl;
		std::cout << "Results will be written into file named " << strConsoleCIn.str() << std::endl;
		unsigned nState = 0;
		for (AngNum l1 = 0; l1 <= max_l1; ++l1)
			for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2)
				for (FreqNum k = 1; k <= MaxK; ++k)
					if (l1 == l2) {
						if ((k+Spin-L)%2 != 0)
							++nState;
					} else
						++nState;

		std::cout << nState << " states" << std::endl;
		std::cout << "Generating states...";
		std::valarray<State> ArrayState(nState);
		nState = 0;
		for (AngNum l1 = 0; l1 <= max_l1; ++l1)
			for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2)
				for (FreqNum k = 1; k <= MaxK; ++k)
					if (l1 == l2) {
						if ((k+Spin-L)%2 != 0) {
//						std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
							ArrayState[nState++] = {k, l1, l2};
						}
					} else {
//					std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
						ArrayState[nState++] = {k,l1,l2};
					}
		std::cout << "done" << std::endl;
		std::cout << nState << " states" << std::endl;

		std::cout << "Calculating C matrix elements...";
		std::chrono::high_resolution_clock::time_point tic = std::chrono::high_resolution_clock::now();

		// multiply all by 4/M_PI
		for (unsigned row = 0; row < nState; ++row) {
			unsigned col;
			for (col = 0; col < nState-1; ++col) {
				double CElem = CGCIntegrateYYCYY(ArrayState[row], ArrayState[col], L);
				if (ArrayState[col].l1 != ArrayState[col].l2) {
					CElem -= PlusMinus(ArrayState[col].k + Spin + ArrayState[col].l1 + ArrayState[col].l2 - L)*CGCIntegrateYYCYY(ArrayState[row],ArrayState[col], L, true);
				}
				COut << CElem*4/M_PI << ',';
			}
			double CElem = CGCIntegrateYYCYY(ArrayState[row], ArrayState[col], L);
			if (ArrayState[col].l1 != ArrayState[col].l2) {
				CElem -= PlusMinus(ArrayState[col].k + Spin + ArrayState[col].l1 + ArrayState[col].l2 - L)*CGCIntegrateYYCYY(ArrayState[row],ArrayState[col], L, true);
			}
			COut << CElem*4/M_PI << endl;
		}

		std::chrono::duration<double> toc = std::chrono::high_resolution_clock::now() - tic;
		std::cout << "done..." << toc.count() << " seconds" << std::endl;

		COut.close();
	}
}

void EigenVec(AngNum Spin, AngNum L, AngNum max_l1, FreqNum MaxK, double R) {
	std::cout << "Spin : " << Spin << '\n' << "Total angular momentum (L) : " << L << '\n' << "Max l1 : " << max_l1 << '\n' << "Max K : " << MaxK << std::endl;
	std::stringstream strConsoleIn;
	strConsoleIn << Spin << '_' << L << '_' << max_l1 << '_' << MaxK << '_' << R << "_eigvec.csv";
	if(fileExists(strConsoleIn.str())) {
		std::cout << "file " << strConsoleIn.str() << " already exists. Skipping calculation" << std::endl;
	}
	else {
		unsigned nState = 0;
		for (AngNum l1 = 0; l1 <= max_l1; ++l1)
			for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2)
				for (FreqNum k = 1; k <= MaxK; ++k)
					if (l1 == l2) {
						if ((k+Spin-L)%2 != 0)
							++nState;
					} else
						++nState;

		std::cout << nState << " states" << std::endl;
		std::cout << "Generating states...";
		std::valarray<State> ArrayState(nState);
		nState = 0;
		for (AngNum l1 = 0; l1 <= max_l1; ++l1)
			for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2)
				for (FreqNum k = 1; k <= MaxK; ++k)
					if (l1 == l2) {
						if ((k+Spin-L)%2 != 0) {
							//						std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
							ArrayState[nState++] = {k, l1, l2};
						}
					} else {
						//					std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
						ArrayState[nState++] = {k,l1,l2};
					}
		std::cout << "done" << std::endl;
		std::cout << nState << " states" << std::endl;

		std::cout << "Calculating matrices...";
		mat M1, CMatrix;
		std::chrono::high_resolution_clock::time_point tic = std::chrono::high_resolution_clock::now();
		HamiltonianNearMatrix(M1, CMatrix, ArrayState, Spin, L);
		std::chrono::duration<double> toc = std::chrono::high_resolution_clock::now() - tic;
		std::cout << "done..." << toc.count() << " seconds" << std::endl;

		//delete states
//	ArrayState.resize(0);

		// multiply all by 4/M_PI
		M1 *= 4/M_PI;
		CMatrix *= 4/M_PI;

		std::cout << "calculating eigenvectors...";
		tic = std::chrono::high_resolution_clock::now();

		vec eigenvalue;
		mat eigenvector;
		std::ofstream EigOut;
		eig_sym(eigenvalue, eigenvector, M1+R*CMatrix);
		EigOut.open(strConsoleIn.str());
		std::cout << "data will be written to " << strConsoleIn.str();
		for (unsigned row = 0; row < nState; ++row) {
			EigOut << ArrayState[row].l1 << ',' << ArrayState[row].l2 << ',' << ArrayState[row].k << ',';
			for (unsigned col = 0; col < nState; ++col)
				EigOut << eigenvector.at(row,col) << ',';
			EigOut << std::endl;
		}
		toc = std::chrono::high_resolution_clock::now() - tic;
		std::cout << "done..." << toc.count() << " seconds" << std::endl;
		EigOut.close();
	}
}

void HamiltonianFarMatrix(const std::vector<StateHlike> &state, mat &Hamiltonian, double R, AngNum L, AngZNum M) {
//	std::chrono::high_resolution_clock::time_point tic = std::chrono::high_resolution_clock::now();
//	std::chrono::duration<double> toc = std::chrono::high_resolution_clock::now() - tic;
//	std::cout << "done..." << toc.count() << " seconds" << std::endl;
	const size_t dim(state.size());
	Hamiltonian.resize(dim, dim);
	#pragma omp parallel for schedule(guided)
	for (size_t row = 0; row < dim; ++row) {
		for (size_t col = 0; col <= row; ++col) {
			const AngNum rowl1(state[row].l1), &rowl2(state[row].l2);
			const AngNum coll1(state[col].l1), &coll2(state[col].l2);
			const PrincipalQN rowN(state[col].n), colN(state[row].n);

			double summ1m2 = 0;
			for (AngZNum rowm1 = -rowl1; rowm1 <= rowl1; ++rowm1) {//row m1 loop
				AngZNum rowm2 = M - rowm1;
				for (AngZNum colm1 = -coll1; colm1 <= coll1; ++colm1) {//column m1 loop
					AngZNum colm2 = M - colm1;
					//begin calculating multipole expansion
					double sumMultipoleExpansion(0.);
					for (AngNum l = Max3(Diff(rowl1, coll1), Diff(rowl2, coll2),1); l <= Min(rowl1+coll1,rowl2+coll2); ++l) {//l loop of multipole expansion
//				std::cout << "l = " << l << std::endl;
						double SumPMGG(0.);
						for (AngZNum m = -l; m <= l; ++m) {//m loop of multipole expansion
							SumPMGG += PlusMinus(m + M) * Gaunt(rowl1,-rowm1, l, m, coll1, colm1) * Gaunt(rowl2, -rowm2, l, -m, coll2, colm2);
						}
						double PowerRho(1.);
						for (int j = 0; j < l+1; ++j)
							PowerRho *= R;
						sumMultipoleExpansion += M_PI/(2*l+1) * MultipoleMatrixElelement(rowN, rowl1, colN, coll1, l) / PowerRho * SumPMGG; // 2* comes from IntegrateSinSinSecTan = IntegrateSinSinCscCot
					}
					//end calculating multipole expansion

					//multiply clebsch gordan coefficient
					summ1m2 += CGC(rowl1, rowm1, rowl2, rowm2, L, M)
					           * CGC(coll1, colm1, coll2, colm2, L, M)
					           * sumMultipoleExpansion;
				}
			}
			Hamiltonian.at(row,col) = -8*summ1m2;
		}
		Hamiltonian.at(row,row) += Z_He*Z_He/double(state[row].n*state[row].n) + 2.*(Z_He-1)/R + (4 - state[row].l1*(state[row].l1 + 1) - state[row].l2*(state[row].l2 + 1)/3.)/R/R;
	}
	Hamiltonian = symmatl(Hamiltonian);
}

double EigenvalueTableFar(PrincipalQN nMin, PrincipalQN nMax, AngNum L, AngNum M) {
	std::stringstream strConsoleIn;
	strConsoleIn << "Far_" << nMin << '-' << nMax << '_' << L << ".csv"; //create object for filename
	if(fileExists(strConsoleIn.str())) { //check if file exists
		std::cout << "file " << strConsoleIn.str() << " already exists. Skipping calculation" << std::endl;
	}
	else { //calculate if file does not exist
		std::ofstream EigOut(strConsoleIn.str());

		std::cout << "n : " << nMin << '-' << nMax << " Total angular momentum (L) : " << L << '\n' << std::endl;
		std::cout << "Results will be written into file named " << strConsoleIn.str() << std::endl;

		std::vector<StateHlike> ArrayState;
		std::cout << "l1,l2" << std::endl;
		for (PrincipalQN n = nMin; n <= nMax; ++n)
			for (AngNum l2 = 0; l2 < n; ++l2)
				for (AngNum l1 = Diff(l2,L); l1 <= l2+L; ++l1) {
					ArrayState.push_back({n,l1,l2});
				}
		size_t nState = ArrayState.size();
		std::cout << nState << " states" << std::endl;

//	fill matrix
		mat Hamiltonian;
		mat eigvec;
		vec eigval[1000];
//		std::cout << "eigenvalue : " << std::endl;
		double dR(0.1);
#pragma omp parallel for ordered private(eigvec, Hamiltonian)
		for (unsigned i = 1; i <= 1000; ++i) {
			double R(dR*i);
			std::cout << R << '\t' << std::endl;
			//	calculate only lower triangle elements
//			std::cout << "calculating Hamiltonian...";
			HamiltonianFarMatrix(ArrayState,Hamiltonian, R, L); // calculate Hamiltonian matrix
//			std::cout << "done" << std::endl;
//			std::cout << "calculating eigenvalues...";
			eig_sym(eigval[i-1], eigvec, Hamiltonian); //calculate eigenvalues and eigenvectors
//			std::cout << "done" << std::endl;
		}

		for (unsigned i = 1; i < 1000; ++i) {
			EigOut << i*dR << ',';
			for (size_t j = 0; j < eigval[i-1].n_rows; ++j) {
				EigOut << -eigval[i-1].at(eigval[i-1].n_rows-1-j) << ',';
//				std::cout << '\t' << j << std::endl;
			}
			EigOut << std::endl;
		}
		EigOut.close();
	}
}