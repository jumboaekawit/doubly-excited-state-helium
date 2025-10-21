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
#include <boost/math/special_functions/bernoulli.hpp>
#include <boost/math/special_functions/factorials.hpp>

#include "MyFunction.h"
#include "QuantumAtomic.h"
#include "integrate.h"

#define dR 0.1
#define nGrid 2000

using  boost::math::bernoulli_b2n;
using  boost::math::factorial;

double Sec2Coeff(unsigned p) {
	double sum(0.);
	for (unsigned q = 0; q <= p; ++q)
		sum += (bernoulli_b2n<double>(q)*bernoulli_b2n<double>(p-q)*(pow(-2,2*(p-q)+1)+pow(2,2*p)-pow(2,2*q+1)+4))/(factorial<double>(2*q)*factorial<double>(2*(p-q)));
	return sum;
}

double Csc2Coeff(unsigned p) {
	double sum(0.);
	for (unsigned q = 0; q <= p; ++q)
		sum += (bernoulli_b2n<double>(q)*bernoulli_b2n<double>(p-q)*(pow(-2,2*(p-q)+1)+pow(2,2*p)-pow(2,2*q+1)+4))/(factorial<double>(2*q)*factorial<double>(2*(p-q)));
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
//	if (rowk == colk && rowl1 == coll1 && rowl2 == coll2) //-\pi k^2
//		sum -= M_PI*rowk*rowk;
	if (rowl1 == coll1 && rowl2 == coll2) {
		sum -= (PlusMinusDiff(rowk, colk) * rowl1 * (rowl1 + 1) + rowl2 * (rowl2 + 1)) * Min(rowk, colk) *
			   M_PI;//-L_1^2/cos^2 - L_2^2/sin^2
		if (rowk == colk) //-\pi k^2
			sum -= M_PI*rowk*rowk;
	}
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
		C -= 4*M_PI/(2*l+1) * IntegrateSinSinSecTanPlusSinSinCscCot(rowk, colk, l) * SumLoopm;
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
				C -= 4*M_PI/(2*l+1) * IntegrateSinSinSecTanPlusSinSinCscCot(rowk, colk, l) * SumPMGG; // 2* comes from IntegrateSinSinSecTan = IntegrateSinSinCscCot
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

double IntegrateSumM6Y(const StateHlike &rowState, const StateHlike &colState, double R, AngNum L, AngZNum M) {
	const AngNum rowl1 = rowState.l1, &rowl2 = rowState.l2;
	const AngNum coll1 = colState.l1, &coll2 = colState.l2;
	const PrincipalQN rowN(rowState.n), colN(colState.n);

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
				sumMultipoleExpansion += M_PI/(2*l+1) * MultipoleMatrixElelement(rowN, rowl1, colN, coll1, l, Z_He) / PowerRho * SumPMGG; // 2* comes from IntegrateSinSinSecTan = IntegrateSinSinCscCot
			}
			//end calculating multipole expansion

			//multiply clebsch gordan coefficient
			summ1m2 += CGC(rowl1, rowm1, rowl2, rowm2, L, M)
			           * CGC(coll1, colm1, coll2, colm2, L, M)
			           * sumMultipoleExpansion;
		}
	}

	summ1m2 *= -8;

	return summ1m2;
}

void HamiltonianNearMatrix(mat &M1, mat &CMatrix, const std::vector<State> &ArrayState, AngNum Spin, AngNum L) {
	std::size_t nState = ArrayState.size();
	M1.set_size(nState, nState), CMatrix.set_size(nState, nState);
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

bool fileExists(const std::string& filename)
{
	struct stat buf;

//	std::cout << "forced to overwrite" << std::endl;
//	return false;
	return stat(filename.c_str(), &buf) != -1;
}

static size_t VecState(std::vector<State> &vs, AngNum Spin, AngNum L, AngNum max_l1, FreqNum MaxK) {
	vs.resize(0);
	for (AngNum l1 = 0; l1 <= max_l1; ++l1)
		for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2)
			for (FreqNum k = 1; k <= MaxK; ++k)
				if (l1 == l2) {
					if ((k+Spin-L)%2 != 0) {
//						std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
						vs.push_back({k, l1, l2});
					}
				} else {
//					std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
					vs.push_back({k,l1,l2});
				}
	return vs.size();
}

static size_t CountState(AngNum Spin, AngNum L, AngNum max_l1, FreqNum MaxK) {
	size_t count(0);
	for (AngNum l1 = 0; l1 <= max_l1; ++l1)
		for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2)
			for (FreqNum k = 1; k <= MaxK; ++k)
				if (l1 == l2)
					if ((k+Spin-L)%2 != 0)
						++count;
				else
					++count;
	return count;
}

void EVV(AngNum Spin, AngNum L, AngNum max_l1, FreqNum MaxK, vec &eigenvalue, mat& eigenvector, double R) { //takes S, L, and range of l1 and k, gives corresponding eigenvalues and eigenvectors
	std::stringstream ssFileName;
	std::stringstream ssFolderName;
	ssFileName << Spin << '_' << L << '_' << max_l1 << '_' << MaxK << ".csv";
	ssFolderName << Spin << '_' << L << '_' << max_l1 << '_' << MaxK;

	std::vector<State> ArrayState;
//	for (AngNum l1 = 0; l1 <= max_l1; ++l1)
//		for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2)
//			for (FreqNum k = 1; k <= MaxK; ++k)
//				if (l1 == l2) {
//					if ((k+Spin-L)%2 != 0) {
////						std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
//						ArrayState.push_back({k, l1, l2});
//					}
//				} else {
////					std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
//					ArrayState.push_back({k,l1,l2});
//				}
	const std::size_t nState(VecState(ArrayState,Spin,L,max_l1,MaxK));


	const unsigned nProcs(omp_get_max_threads());
	std::chrono::high_resolution_clock::time_point tic;
	std::chrono::duration<double> toc(0);
	mat M1, CMatrix;
	std::string M1filename("cache/M1_" + ssFileName.str());
	std::string Cfilename("cache/C_" + ssFileName.str());
	if(fileExists(M1filename) && fileExists(Cfilename)) {
		std::cout << "loading matrix from cache...";
		tic = std::chrono::high_resolution_clock::now();
		std::ifstream M1In(M1filename);
		std::ifstream CIn(Cfilename);
		M1.set_size(nState, nState);
		CMatrix.set_size(nState, nState);
		for (unsigned row = 0; row < nState; ++row)
			for (unsigned col = 0; col < nState; ++col) {
				M1In >> M1.at(row,col);
				CIn >> CMatrix.at(row,col);
			}
		M1In.close();
		CIn.close();
		toc = std::chrono::high_resolution_clock::now() - tic;
		std::cout << "done..." << toc.count() << " seconds" << std::endl;
	} else {
		std::cout << "Calculating hamiltonian matrix elements...";
		tic = std::chrono::high_resolution_clock::now();
		HamiltonianNearMatrix(M1, CMatrix, ArrayState, Spin, L);
		std::ofstream M1Out(M1filename);
		std::ofstream COut(Cfilename);
		for (unsigned row = 0; row < nState; ++row) {
			for (unsigned col = 0; col < nState; ++col) {
				M1Out << M1.at(row,col) << ' ';
				COut << CMatrix.at(row,col) << ' ';
			}
			M1Out << std::endl;
			COut << std::endl;
		}
		M1Out.close();
		COut.close();
		toc = std::chrono::high_resolution_clock::now() - tic;
		std::cout << "done..." << toc.count() << " seconds" << std::endl;
	}

	ArrayState.resize(0);

	// multiply all by 4/M_PI
	M1 *= -4/M_PI;
	CMatrix *= -4/M_PI;
	eig_sym(eigenvalue, eigenvector, M1 + R*CMatrix);
}

void DPhi(AngNum Spin, AngNum L, AngNum max_l1, FreqNum MaxK) {
	mat PhiMatArr[3];
	vec EArr[3];

	const unsigned nPoint(100);
	double w[nPoint], x[nPoint];
	GLaQGetWX(100, w, x);
	//first grid

	size_t nState(CountState(Spin, L, max_l1, MaxK));
	//matrix of Phi its derivative and sandwich
	mat dPhiMat, ddPhiMat;

	double IntPhidPhi[nState]{0.}, IntPhiddPhi[nState]{0.};
	double epsilon(1e-2);
	for (unsigned iPoint = 0; iPoint < nPoint; ++iPoint) {
		EVV(Spin, L, max_l1, MaxK, EArr[0], PhiMatArr[0], x[iPoint]-epsilon);
		EVV(Spin, L, max_l1, MaxK, EArr[1], PhiMatArr[1], x[iPoint]);
		EVV(Spin, L, max_l1, MaxK, EArr[2], PhiMatArr[2], x[iPoint]+epsilon);

		dPhiMat = (PhiMatArr[2] - PhiMatArr[0])/(2*epsilon);
		ddPhiMat = (PhiMatArr[2] - 2*PhiMatArr[1] + PhiMatArr[0])/(epsilon*epsilon);
		mat &Phi(PhiMatArr[1]);

		//separate integration result of each mu
		for (unsigned mu = 0; mu < nState; ++mu) {
			IntPhidPhi[mu] += w[iPoint]*as_scalar(Phi.col(mu).t()*dPhiMat.col(mu));
			IntPhiddPhi[mu] += w[iPoint]*as_scalar(Phi.col(mu).t()*ddPhiMat.col(mu));
		}
	}

	std::ofstream IntPhiddPhiOut("IntddPhi.txt");

	for (unsigned mu = 0; mu < nState; ++mu) {
		IntPhiddPhiOut << IntPhiddPhi[mu] << std::endl;
	}

//	EVV(Spin, L, max_l1, MaxK, EArr[0], PhiMatArr[0], dR);
//	EVV(Spin, L, max_l1, MaxK, EArr[1], PhiMatArr[1], dR*2);
//	EVV(Spin, L, max_l1, MaxK, EArr[3], PhiMatArr[3], dR*3);
//	dPhiMat = (PhiMatArr[1]-PhiMatArr[0])/dR;
//	ddPhiMat = (PhiMatArr[2] - 2*PhiMatArr[1] + PhiMatArr[0])/dR/dR;
//	//grids in the middle
//	for (unsigned i = 1; i < nGrid-1; ++i) {
//		for (unsigned ii = 0; ii <3; ++ii)
//			EVV(Spin, L, max_l1, MaxK, EArr[ii], PhiMatArr[i], dR*(i+ii));
//		dPhiMat = (PhiMatArr[2]-PhiMatArr[0])/(2*dR);
//		ddPhiMat = (PhiMatArr[2] - 2*PhiMatArr[1] + PhiMatArr[0])/dR/dR;
//	}
//
//	EVV(Spin, L, max_l1, MaxK, EArr[0], PhiMatArr[0], dR*(nGrid-2));
//	EVV(Spin, L, max_l1, MaxK, EArr[1], PhiMatArr[1], dR*(nGrid-1));
//	EVV(Spin, L, max_l1, MaxK, EArr[3], PhiMatArr[3], dR*nGrid);
//	dPhiMat = (PhiMatArr[1]-PhiMatArr[0])/dR;
//	ddPhiMat = (PhiMatArr[2] - 2*PhiMatArr[1] + PhiMatArr[0])/dR/dR;
}

void EigenValueTable(AngNum Spin, AngNum L, AngNum max_l1, FreqNum MaxK) {

	std::stringstream ssFileName;
	std::stringstream ssFolderName;
	ssFileName << Spin << '_' << L << '_' << max_l1 << '_' << MaxK << ".csv";
    ssFolderName << Spin << '_' << L << '_' << max_l1 << '_' << MaxK;

	if(fileExists("data/" + ssFileName.str())) {
		std::cout << "file " << ssFileName.str() << " already exists. Skipping calculation" << std::endl;
	}
	else {
//		std::ofstream EOut(ssFileName.str());

		std::cout << "Spin : " << Spin << '\n' << "Total angular momentum (L) : " << L << '\n' << "Max l1 : " << max_l1 << '\n' << "Max K : " << MaxK << std::endl;
		std::cout << "Results will be written into file named " << ssFileName.str() << std::endl;
		std::vector<State> ArrayState;
//
//		for (AngNum l1 = 0; l1 <= max_l1; ++l1)
//			for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2)
//				for (FreqNum k = 1; k <= MaxK; ++k)
//					if (l1 == l2) {
//						if ((k+Spin-L)%2 != 0) {
//							ArrayState.push_back({k, l1, l2});
//						}
//					} else {
//						ArrayState.push_back({k,l1,l2});
//					}

		const std::size_t nState(VecState(ArrayState,Spin,L,max_l1,MaxK));
		std::cout << "done" << std::endl;
		std::cout << nState << " states" << std::endl;
		const std::size_t nPair(nState-1);
		std::cout << nPair << " pairs" << std::endl;

		std::chrono::high_resolution_clock::time_point tic;
		std::chrono::duration<double> toc;

		const unsigned nProcs(omp_get_max_threads());
		mat M1, CMatrix;

		std::string M1filename("cache/M1_" + ssFileName.str());
		std::string Cfilename("cache/C_" + ssFileName.str());
		if(fileExists(M1filename) && fileExists(Cfilename)) {
			std::cout << "loading matrix from cache...";
			tic = std::chrono::high_resolution_clock::now();
			std::ifstream M1In(M1filename);
			std::ifstream CIn(Cfilename);
			M1.set_size(nState, nState);
			CMatrix.set_size(nState, nState);
			for (unsigned row = 0; row < nState; ++row)
				for (unsigned col = 0; col < nState; ++col) {
					M1In >> M1.at(row,col);
					CIn >> CMatrix.at(row,col);
				}
			M1In.close();
			CIn.close();
			toc = std::chrono::high_resolution_clock::now() - tic;
			std::cout << "done..." << toc.count() << " seconds" << std::endl;
		} else {
			std::cout << "Calculating hamiltonian matrix elements...";
			tic = std::chrono::high_resolution_clock::now();
			HamiltonianNearMatrix(M1, CMatrix, ArrayState, Spin, L);
			std::ofstream M1Out(M1filename);
			std::ofstream COut(Cfilename);
			for (unsigned row = 0; row < nState; ++row) {
				for (unsigned col = 0; col < nState; ++col) {
					M1Out << M1.at(row,col) << ' ';
					COut << CMatrix.at(row,col) << ' ';
				}
				M1Out << std::endl;
				COut << std::endl;
			}
			M1Out.close();
			COut.close();
			toc = std::chrono::high_resolution_clock::now() - tic;
			std::cout << "done..." << toc.count() << " seconds" << std::endl;
		}

		//delete states
		ArrayState.resize(0);

		// multiply all by 4/M_PI
		M1 *= -4/M_PI;
		CMatrix *= -4/M_PI;

		vec eigval[nProcs];
		mat eigvec[nProcs];
		unsigned nWorkDone(0);
		unsigned nWork(nGrid);
//		std::cout << "Calculating eigenvalue table...";
		tic = std::chrono::high_resolution_clock::now();
		unsigned idx[static_cast<unsigned>(nState)];
		for (unsigned i = 0; i < nState; ++i) {
			idx[i] = i;
		}

		std::cout << "copy to old eigenvalue//eigenvector...";
		eig_sym(eigval[0], eigvec[0], M1 + dR*CMatrix); //calculate first eigenvalues and eigenvectors
//		vec eigval_old(eigval[0]);
		mat eigvec_old(eigvec[0]);
		std::cout << "done" << std::endl;

		bool was_approaching[nPair]{true};
		bool approaching[nPair]{true};
		std::ofstream EOut("data/" + ssFileName.str());
		while (nWork > nWorkDone) {
			unsigned WorkChunk( nProcs < (nWork-nWorkDone) ? nProcs : nWork-nWorkDone);
//			std::cout << "begin a chunk...";

//			#pragma omp parallel for
			for (unsigned i = 0; i < WorkChunk; ++i) {
				double R((nWorkDone + i + 1)*dR);
				eig_sym(eigval[i], eigvec[i], M1 + R*CMatrix); //calculate eigenvalues and eigenvectors
				eigval[i] /= R*R;
			}

			// compare old and current eigenvalues/eigenvectors
			for (unsigned i = 0; i < WorkChunk; ++i) {
				double R((nWorkDone + i + 1)*dR);
				vec &E=eigval[i];
				mat &evec=eigvec[i];

//				std::cout << "work # " << i + nWorkDone << std::endl;
//				#pragma omp parallel for schedule(guided)
				for (unsigned j = 0; j < nPair; ++j) {
					if ((E.at(j+1) > 0) || (E.at(j) > 0))
						continue;
					if (E.at(j+1) == E.at(j))
						continue;

					// check to swap
//						std::cout << "check to swap...";
					double ProjSame[2];
					double ProjCross[2];
//						std::cout << "cross projection " << j << " vs " << j+1 << std::endl;
					ProjCross[0] = as_scalar(eigvec_old.col(j+1).t()*evec.col(j));
					ProjCross[1] = as_scalar(eigvec_old.col(j).t()*evec.col(j+1));

//						std::cout << "in-line projection" << std::endl;
					ProjSame[0] = as_scalar(eigvec_old.col(j).t()*evec.col(j));
					ProjSame[1] = as_scalar(eigvec_old.col(j+1).t()*evec.col(j+1));

					double ProbCross(ProjCross[0]*ProjCross[0] + ProjCross[1]*ProjCross[1]);
					double ProbSame(ProjSame[0]*ProjSame[0] + ProjSame[1]*ProjSame[1]);
					// check to swap line
					if (ProbCross > 3*ProbSame) {
//							std::cout << "crossing detected, switching line...";
//						#pragma openmp critical
						{
							std::cout << "R = " << R << " : \t";
							std::cout << "switch " << j << '(' << idx[j] << ')' << " and " << j+1 << '(' << idx[j+1] << ')' << std::endl;
							unsigned mark0(0), mark1(0);
							for (unsigned k = 0; k < nState; ++k) {
								if (idx[k] == j)
									mark0 = k;
								if (idx[k] == j+1)
									mark1 = k;
							}
							idx[mark0] = j+1;
							idx[mark1] = j;
						}
					}
//						std::cout << "done" << std::endl;
				}
//				eigval_old = eigval[i];
				eigvec_old = evec;

//				write to file
//				std::cout << i << ',';
				EOut << R << ',';
				for (unsigned j = 0; j < nState; ++j) {
					EOut << eigval[i].at(idx[j]) << ',';
				}
				EOut << std::endl;

                std::ofstream evOut("data/eigenvector/" + ssFolderName.str() + "/R=" + std::to_string(R) + ".txt");
                for (unsigned col = 0; col < nState; ++col) {
                    for (const auto &v : eigvec[i].col(col))
                        evOut << v << ' ';
                    evOut << std::endl;
                }
                evOut.close();
            }
			nWorkDone += WorkChunk;
//			std::cout << "done" << std::endl;
		}
		EOut.close();
		toc = std::chrono::high_resolution_clock::now() - tic;
		std::cout << "done..." << toc.count() << " seconds" << std::endl;
	}
}

void HamiltonianFarMatrix(const std::vector<StateHlike> &state, std::valarray<mat> &HamiltonianArray, AngNum L, AngZNum M) {
//	std::chrono::high_resolution_clock::time_point tic = std::chrono::high_resolution_clock::now();
//	std::chrono::duration<double> toc = std::chrono::high_resolution_clock::now() - tic;
//	std::cout << "done..." << toc.count() << " seconds" << std::endl;

	const size_t dim(state.size());

	//determine size of HamiltonianArray
	unsigned nLayer(0);
	for (size_t row = 0; row < dim; ++row) {
		for (size_t col = 0; col <= row; ++col) {
			const AngNum rowl1(state[row].l1), &rowl2(state[row].l2);
			const AngNum coll1(state[col].l1), &coll2(state[col].l2);
			for (AngNum l = 0; l <= Min(rowl1 + coll1, rowl2 + coll2); ++l) {//l loop of multipole expansion split into slices
				nLayer = Max(nLayer, Min(rowl1 + coll1, rowl2 + coll2));
			}
		}
	}
	std::cout << "max n of R^n is " << nLayer << std::endl;
	nLayer += 2; // begins from 0 to l+1

	HamiltonianArray.resize(nLayer);
	for (auto &H : HamiltonianArray) {
		H.set_size(dim, dim);
		H.fill(fill::zeros);
	}

	#pragma omp parallel for schedule(guided)
	for (size_t row = 0; row < dim; ++row) {
		for (size_t col = 0; col <= row; ++col) {
			const AngNum rowl1(state[row].l1), &rowl2(state[row].l2);
			const AngNum coll1(state[col].l1), &coll2(state[col].l2);
			const PrincipalQN rowN(state[col].n), colN(state[row].n);

			for (AngNum l = Max3(Diff(rowl1, coll1), Diff(rowl2, coll2),1); l <= Min(rowl1+coll1,rowl2+coll2); ++l) {//l loop of multipole expansion split into slices
				double summ1m2(0.);
				for (AngZNum rowm1 = -rowl1; rowm1 <= rowl1; ++rowm1) {//row m1 loop
					for (AngZNum colm1 = -coll1; colm1 <= coll1; ++colm1) {//column m1 loop
						// m2's are determined by transition rule
						AngZNum  rowm2 = M - rowm1;
						AngZNum  colm2 = M - colm1;
						for (AngZNum m = -l; m <= l; ++m) {//m loop of multipole expansion
							summ1m2 += PlusMinus(m + M) * Gaunt(rowl1,-rowm1, l, m, coll1, colm1) * Gaunt(rowl2, -rowm2, l, -m, coll2, colm2) * CGC(rowl1, rowm1, rowl2, rowm2, L, M) * CGC(coll1, colm1, coll2, colm2, L, M) * MultipoleMatrixElelement(rowN, rowl2, colN, coll2, l ,2);
						}
					}
				}
				// R^(l+1)
				HamiltonianArray[l+1].at(row, col) = 8*M_PI/(2*l+1) * summ1m2;
			}
		}
		// diagonal R^0
		HamiltonianArray[0].at(row,row) -= Z_He*Z_He/double(state[row].n*state[row].n);
		// diagonal R^1
		HamiltonianArray[1].at(row,row) -= 2.*(Z_He-1);
		// diagonal R^2
		HamiltonianArray[2].at(row,row) -= (4 - state[row].l1*(state[row].l1 + 1) - state[row].l2*(state[row].l2 + 1)/3.);

	}
	for (auto &H : HamiltonianArray)
		H = symmatl(H);
}

void EigenvalueTableFar(PrincipalQN nMin, PrincipalQN nMax, AngNum L, AngNum M) {
	std::stringstream strConsoleIn;
	strConsoleIn << "data/Far_" << nMin << '-' << nMax << '_' << L << ".csv"; //create object for filename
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
		size_t dim = ArrayState.size();
		std::cout << dim << " states" << std::endl;

//	fill matrix
		const unsigned nProcs(omp_get_num_procs());
		std::cout << nProcs << " processors" << std::endl;
		std::valarray<mat> HamiltonianArray;
		HamiltonianFarMatrix(ArrayState,HamiltonianArray, L); // calculate Hamiltonian matrix layers
		mat Hamiltonian[nProcs];
		for (unsigned i = 0; i < nProcs; ++i) {
			Hamiltonian[i].set_size(dim, dim);
		}
		mat eigvec[nProcs];
		vec eigval[nProcs];
//		std::cout << "eigenvalue : " << std::endl;

		unsigned nWork(nGrid*5); // number of work equals 10 times number of grid
		unsigned nWorkDone(0); // count the grids that has been calculated
		while (nWork > nWorkDone) {
			unsigned WorkChunk( nProcs < (nWork-nWorkDone) ? nProcs : nWork-nWorkDone);
//			std::cout << "begin a chunk...";

			#pragma omp parallel for // ordered
			for (unsigned i = 0; i < WorkChunk; ++i) {
				Hamiltonian[i].fill(fill::zeros);
				double R(dR*(i + nWorkDone + 1));
				double Rpow(1.);
//				#pragma omp critical
				//limit layer to R^2
				for (unsigned int nLayer = 0; nLayer < Min(3, HamiltonianArray.size()); ++nLayer) {
					Hamiltonian[i] += HamiltonianArray[nLayer]/Rpow;
					Rpow *= R;
				}

//				layers unlimited
//				for (const auto & h_layer : HamiltonianArray) {
//					Hamiltonian[i] += h_layer/Rpow;
//					Rpow *= R;
//				}
				eig_sym(eigval[i], eigvec[i], Hamiltonian[i]); //calculate eigenvalues and eigenvectors
			}

//			#pragma omp critical
			for (unsigned i = 0; i < WorkChunk; ++i) {
//				std::cout << i << ',';
				EigOut << (nWorkDone + i + 1)*dR << ',';
				for (const auto &ev : eigval[i]) {
					EigOut << ev << ',';
				}
				EigOut << std::endl;
			}
			nWorkDone += WorkChunk;
//			std::cout << "done" << std::endl;
		}
		EigOut.close();
	}
}