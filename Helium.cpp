//
// Created by Jumbo on 17/1/2561.
//
#include <iostream>
using namespace std;
#include <cmath>
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_errno.h> //GSL error handler
#include <boost/math/special_functions/laguerre.hpp>
#include <omp.h>
#include "SinSinSecTanPlusSinSinCscCot.h"
#include "Helium.h"
#include <fstream>
#include <string>
#include <ctime>
#include <chrono>
#include <boost/math/special_functions/spherical_harmonic.hpp>

#include "MyFunction.h"
#include "QuantumAtomic.h"
#include "integrate.h"
#include "EncodeInt.h"

#define dR 0.05
#define RNumGrid 20000
#define MulToInt 1000000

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
		sum -= (PlusMinusDiff(rowk, colk) * rowl1 * (rowl1 + 1) + rowl2 * (rowl2 + 1)) * Min(rowk, colk) * M_PI;//-L_1^2/cos^2 - L_2^2/sin^2
		if (rowk == colk) //-\pi k^2
			sum -= M_PI*rowk*rowk;
	}
	return sum;
}

/*double IntegrateYYCYY(const State &rowState, const State &colState, const AngZNum rowm1, const AngZNum rowm2,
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
}*/

double CGCIntegrateYYCYY(const State &rowState, const State &colState, AngNum L, bool Exchange, AngZNum M) {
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

/*double IntegrateSumM6Y(const StateHlike &rowState, const StateHlike &colState, double R, AngNum L, AngZNum M) {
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
}*/

void HamiltonianNearMatrix(MatrixXd &M1, MatrixXd &CMatrix, const std::vector<State> &ArrayState, AngNum Spin, AngNum L) {
	std::size_t nState = ArrayState.size();
	M1.resize(nState, nState), CMatrix.resize(nState, nState);
//	time_t t = time(0);
	#pragma omp parallel for schedule(guided)
	for (std::size_t row = 0; row < nState; ++row)
		for (std::size_t col = 0; col <= row; ++col) {
			M1(row,col) = MatPart1(ArrayState[row], ArrayState[col]);
			CMatrix(row,col) = CGCIntegrateYYCYY(ArrayState[row], ArrayState[col], L);
			if (ArrayState[col].l1 != ArrayState[col].l2)
				CMatrix(row,col) -= PlusMinus(ArrayState[col].k + Spin + ArrayState[col].l1 + ArrayState[col].l2 - L)*CGCIntegrateYYCYY(ArrayState[row],ArrayState[col], L, true);

		}
	SymmatL(M1);
	SymmatL(CMatrix);
}

std::size_t HeVecState(std::vector<State> &vs, AngNum Spin, AngNum L, AngNum max_l1, FreqNum max_k, unsigned Part) {
	std::cout << "HeVecState() :" << std::endl;
	std::cout << '\t' << "S = " << Spin << std::endl;
	std::cout << '\t' << "L = " << L << std::endl;
	std::cout << '\t' << "max_l1 = " << max_l1 << std::endl;
	std::cout << '\t' << "max_k = " << max_k << std::endl;
	std::cout << '\t' << "part = " << Part << std::endl;

	if(L==0) {
		std::cout << "for L=0, There is only non-zero tiles, forcing Part = 0" << std::endl;
		Part = 0;
	}
	AngNum l2Test(L/2); //l1 <= l2 and |l1-l2| <= L <= l1+l2
	AngNum l1Test(L-l2Test);
//	unsigned TestSize((L%2==0 ? 2 : 1));
	unsigned TestSize(4);
	std::vector<State> TestState(0);
	for (FreqNum k = 1; k <= TestSize; ++k) {
		if (l1Test == l2Test) {
			if ((k+Spin-L)%2 != 0) {
				//						std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
				TestState.push_back({k, l1Test, l2Test});
			}
		} else {
			//					std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
			TestState.push_back({k, l1Test, l2Test});
		}
	}

	std::vector<State> TestZeroTile(0);
	std::vector<State> ZeroTile(0), NonZeroTile(0);
	for (AngNum l1 = 0; l1 <= max_l1; ++l1) {
		for (AngNum l2 = Diff(l1,L); l2 <= l1; ++l2) {
			TestZeroTile.resize(0); //clear vecotr before beginning k loop
			for (FreqNum k = 1; k <= TestSize; ++k) {
				if (l1 == l2) {
					if ((k+Spin-L)%2 != 0) {
						//						std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
						TestZeroTile.push_back({k, l1, l2});
					}
				} else {
					//					std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
					TestZeroTile.push_back({k, l1, l2});
				}
			}
			//test of all element is zero
			bool AllZero(true);
			for(const auto &row : TestState)
				for(const auto &col : TestZeroTile)
					if(CGCIntegrateYYCYY(row, col, L, false, 0) != 0)
						AllZero = false;

			// separate states according to zero or non-zero element
			if(AllZero) {
				for (FreqNum k = 1; k <= max_k; ++k) {
					if (l1 == l2) {
						if ((k+Spin-L)%2 != 0) {
							//						std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
							ZeroTile.push_back({k, l1, l2});
						}
					} else {
						//					std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
						ZeroTile.push_back({k, l1, l2});
					}
				}
			}
			else {
				for (FreqNum k = 1; k <= max_k; ++k) {
					if (l1 == l2) {
						if ((k+Spin-L)%2 != 0) {
							//						std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
							NonZeroTile.push_back({k, l1, l2});
						}
					} else {
						//					std::cout << k << ' ' << l1 << ' ' << l2 << std::endl;
						NonZeroTile.push_back({k, l1, l2});
					}
				}
			}
		}
	}

	vs.resize(0);
	if(Part == 0)
		vs.insert(vs.end(), NonZeroTile.begin(), NonZeroTile.end());
	else if (Part == 1)
		vs.insert(vs.end(), ZeroTile.begin(), ZeroTile.end());
	else {
		vs.insert(vs.end(), NonZeroTile.begin(), NonZeroTile.end());
		vs.insert(vs.end(), ZeroTile.begin(), ZeroTile.end());
	}

	return vs.size();
}

void EigenValueTable(AngNum Spin, AngNum L, AngNum max_l1, FreqNum MaxK, unsigned Part) {

	std::stringstream ssFileName;
	std::stringstream ssFolderName;
	ssFileName << Spin << '_' << L << '_' << max_l1 << '_' << MaxK << '_' << Part << ".txt";
    ssFolderName << Spin << '_' << L << '_' << max_l1 << '_' << MaxK << '_' << Part;

	if(fileExists("data/" + ssFileName.str())) {
		std::cout << "file " << ssFileName.str() << " already exists. Skipping calculation" << std::endl;
	}
	else {

		std::cout << "Spin : " << Spin << '\n' << "Total angular momentum (L) : " << L << '\n' << "Max l1 : " << max_l1 << '\n' << "Max K : " << MaxK << std::endl;
		std::cout << "Results will be written into file named " << ssFileName.str() << std::endl;

		//create array of states
		std::vector<State> ArrayState;
		const std::size_t nState(HeVecState(ArrayState, Spin, L, max_l1, MaxK, Part));
		std::cout << "done" << std::endl;
		std::cout << nState << " states" << std::endl;

		std::chrono::high_resolution_clock::time_point tic;
		std::chrono::duration<double> toc;

		const unsigned nProcs(omp_get_max_threads());
		MatrixXd M1, CMatrix;

		std::string M1filename("cache/M1_" + ssFileName.str());
		std::string Cfilename("cache/C_" + ssFileName.str());
		if(fileExists(M1filename) && fileExists(Cfilename)) {
			std::cout << "loading matrix from cache...";
			tic = std::chrono::high_resolution_clock::now();
			std::ifstream M1In(M1filename);
			std::ifstream CIn(Cfilename);
			M1.resize(nState, nState);
			CMatrix.resize(nState, nState);
			for (unsigned row = 0; row < nState; ++row)
				for (unsigned col = 0; col < nState; ++col) {
					M1In >> M1(row,col);
					CIn >> CMatrix(row,col);
				}
			M1In.close();
			CIn.close();
			toc = std::chrono::high_resolution_clock::now() - tic;
			std::cout << "done..." << toc.count() << " seconds" << std::endl;

			/*std::cout << "rescaling...";
			for(std::size_t i = 0; i < nState; ++i) {
				M1.row(i) *= (ArrayState[i].l2 < ArrayState[i].l1 ? sqrt2 : 1);
				CMatrix.row(i) *= (ArrayState[i].l2 < ArrayState[i].l1 ? sqrt2 : 1);
				M1.col(i) *= (ArrayState[i].l2 < ArrayState[i].l1 ? std::sqrt(0.5) : 1);
				CMatrix.col(i) *= (ArrayState[i].l2 < ArrayState[i].l1 ? std::sqrt(0.5) : 1);
			}
			std::cout << "done" << std::endl;*/
		} else {
			std::cout << "Calculating hamiltonian matrix elements...";
			tic = std::chrono::high_resolution_clock::now();
			HamiltonianNearMatrix(M1, CMatrix, ArrayState, Spin, L);

			std::cout << "rescaling cache...";
			for(std::size_t i = 0; i < nState; ++i) {
				M1.row(i) *= (ArrayState[i].l2 < ArrayState[i].l1 ? sqrt2 : 1);
				CMatrix.row(i) *= (ArrayState[i].l2 < ArrayState[i].l1 ? sqrt2 : 1);
				M1.col(i) *= (ArrayState[i].l2 < ArrayState[i].l1 ? std::sqrt(0.5) : 1);
				CMatrix.col(i) *= (ArrayState[i].l2 < ArrayState[i].l1 ? std::sqrt(0.5) : 1);
			}
			std::cout << "done" << std::endl;

			std::ofstream M1Out(M1filename);
			std::ofstream COut(Cfilename);
			for (unsigned row = 0; row < nState; ++row) {
				for (unsigned col = 0; col < nState; ++col) {
					M1Out << M1(row,col) << ' ';
					COut << CMatrix(row,col) << ' ';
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

//		for swapping table column


		std::cout << "Calculating eigenvalue table...";
		std::ofstream EOut("data/" + ssFileName.str());
//		EncodeInt EvecOut("data/evec_" + ssFileName.str());
//		std::ofstream EvecOut("data/evec_" + ssFileName.str());

		tic = std::chrono::high_resolution_clock::now();
		VectorXd eigval[nProcs];
		MatrixXd eigvec[nProcs];
		MatrixXd Ham[nProcs];
		MatrixXd XtMX(nState, nState);
		std::valarray<MatrixXd> eigvec_Numerical(MatrixXd::Zero(nState, nState), nProcs);
		SelfAdjointEigenSolver<MatrixXd> eigensolver[nProcs];

		eigensolver[0] = SelfAdjointEigenSolver<MatrixXd>(M1 + dR*CMatrix); //calculate first eigenvalues and eigenvectors
		eigval[0] = eigensolver[0].eigenvalues();
//		for first point R == dR
		EOut << dR;
		for (unsigned long long row = 0; row < eigval[0].rows(); ++row) { //writing first set of eigenvalues
			EOut << ' ' << eigval[0](row)/(dR*dR);
		}
		EOut << std::endl;
		eigvec[0] = eigensolver[0].eigenvectors();

		VectorXd eigval_old(eigval[0]);
		MatrixXd eigvec_old(eigvec[0]);

		//begin subsequent data
		unsigned nWorkDone(1);
		while (nWorkDone < RNumGrid) {
			unsigned WorkChunk(Min(nProcs, RNumGrid - nWorkDone));

			// compare old and current eigenvalues/eigenvectors
			#pragma omp parallel for
			for(unsigned iProcs = 0; iProcs < WorkChunk; ++iProcs) {
				double R((nWorkDone + 1 + iProcs)*dR);
				std::cout << "work # " << nWorkDone+iProcs << " R = " << R << "...";
				#pragma omp critical
				{
					Ham[iProcs] = M1 + R*CMatrix;
				}
				eigensolver[iProcs] = SelfAdjointEigenSolver<MatrixXd>(Ham[iProcs]); //calculate first eigenvalues and eigenvectors
				eigval[iProcs] = eigensolver[iProcs].eigenvalues();
//				eigvec[iProcs] = eigensolver[iProcs].eigenvectors();
				std::cout << "done" << std::endl;
			}
/*
//			check eigenvalue flipping, assuming each from iProcs are from slightly different R
			XtMX = eigvec_old.transpose()*CMatrix*eigvec_old;
			for (unsigned row = 0; row < nState; ++row) {
				for(unsigned col = 0; col < row; ++col) { //lower half
					XtMX(row,col) /= ( eigval_old(col)-eigval_old(row) );
				}
				XtMX(row,row) = 0; //diagonal element
				for(unsigned col = row+1; col < nState; ++col) {//upper half
					XtMX(row,col) /= ( eigval_old(col)-eigval_old(row) );
				}
			}

			#pragma omp parallel for
			for(unsigned iProcs = 0; iProcs < WorkChunk; ++iProcs) {
				#pragma omp critical
				{
					eigvec_Numerical[iProcs] = eigvec_old + dR*(iProcs+1)*(eigvec_old*XtMX); //approximate eigenvector from eigvec_old and its derivative
				}
				for(unsigned mu = 0; mu < nState; ++mu)
					if (eigvec[iProcs].col(mu).dot(eigvec_Numerical[iProcs].col(mu)) < -0.5)
						eigvec[iProcs].col(mu) *= -1;
			}
//			finish checking eigenvalue flip
*/
//          writing to file
			for(unsigned iProcs = 0; iProcs < WorkChunk; ++iProcs) {
				double R((nWorkDone + 1 + iProcs)*dR);
				EOut << R;
				for(unsigned long long mu = 0; mu < nState; ++mu) {
					EOut  << ' ' << eigval[iProcs](mu)/(R*R);
				}
				EOut << std::endl;
			}

			eigval_old = eigval[WorkChunk-1];
			eigvec_old = eigvec[WorkChunk-1];
			nWorkDone += WorkChunk;
		}
		EOut.close();
//		EvecOut.close();
		toc = std::chrono::high_resolution_clock::now() - tic;
		std::cout << "done..." << toc.count() << " seconds" << std::endl;
	}
}

void HamiltonianFarMatrix(const std::vector<StateHlike> &state, MatrixXd &Hamiltonian, AngNum L, AngZNum M) {
//	std::chrono::high_resolution_clock::time_point tic = std::chrono::high_resolution_clock::now();
//	std::chrono::duration<double> toc = std::chrono::high_resolution_clock::now() - tic;
//	std::cout << "done..." << toc.count() << " seconds" << std::endl;

	const size_t dim(state.size());

	Hamiltonian = MatrixXd::Zero(dim, dim);

	#pragma omp parallel for schedule(guided)
	for (std::size_t row = 0; row < dim; ++row) {
		const AngNum rowl1(state[row].l1), rowl2(state[row].l2);
		const PrincipalQN rowN(state[row].n);
		for (std::size_t col = 0; col <= row; ++col) {
			const AngNum coll1(state[col].l1), coll2(state[col].l2);
			const PrincipalQN colN(state[col].n);
			double sumCGCGaunt(0.);
			for (AngZNum rowm1 = -rowl1; rowm1 <= rowl1; ++rowm1) {//row m1 loop
				for (AngZNum colm1 = -coll1; colm1 <= coll1; ++colm1) {//column m1 loop
					// m2's are determined by transition rule
					AngZNum rowm2(M - rowm1);
					AngZNum colm2(M - colm1);
					double CGCMulCGC(CGC(rowl1, rowm1, rowl2, rowm2, L, M) * CGC(coll1, colm1, coll2, colm2, L, M));
					for (AngZNum m = -1; m <= 1; ++m) {//m loop of multipole expansion
						sumCGCGaunt += PlusMinus(m + M) * Gaunt(rowl1,-rowm1, 1, m, coll1, colm1) * Gaunt(rowl2, -rowm2, 1, -m, coll2, colm2)*CGCMulCGC;
					}
				}
			}
			// R^(l+1)
			Hamiltonian(row, col) = -(8.*M_PI/3.)*sumCGCGaunt* MultipoleMatrixElelement(rowN, rowl2, colN, coll2, 1 , Z_He);
		}
		Hamiltonian(row, row) += Z_He/3.*MultipoleMatrixElelement(rowN, rowl2, rowN, rowl2, 1 , Z_He) - (rowl1*(rowl1+1) - rowl2*(rowl2+1)/3.);
	}

	SymmatL(Hamiltonian);
}

void HR3(const std::vector<StateHlike> &state, MatrixXd &Hamiltonian, AngNum L, AngZNum M) {
	const size_t dim(state.size());
	Hamiltonian = MatrixXd::Zero(dim, dim);
	for (std::size_t row = 0; row < dim; ++row) {
		const AngNum rowl1(state[row].l1), rowl2(state[row].l2);
		const PrincipalQN rowN(state[row].n);
		for (std::size_t col = 0; col <= row; ++col) {
			const AngNum coll1(state[col].l1), coll2(state[col].l2);
			const PrincipalQN colN(state[col].n);
			double sumCGCGaunt(0.);
			for (AngZNum rowm1 = -rowl1; rowm1 <= rowl1; ++rowm1) {//row m1 loop
				for (AngZNum colm1 = -coll1; colm1 <= coll1; ++colm1) {//column m1 loop
					// m2's are determined by transition rule
					AngZNum rowm2(M - rowm1);
					AngZNum colm2(M - colm1);
					double CGCMulCGC(CGC(rowl1, rowm1, rowl2, rowm2, L, M) * CGC(coll1, colm1, coll2, colm2, L, M));
					for (AngZNum m = -2; m <= 2; ++m) {//m loop of multipole expansion
						sumCGCGaunt += PlusMinus(m + M) * Gaunt(rowl1,-rowm1, 2, m, coll1, colm1) * Gaunt(rowl2, -rowm2, 2, -m, coll2, colm2)*CGCMulCGC;
					}
				}
			}
			// R^(l+1)
			Hamiltonian(row, col) = -(8.*M_PI/3.)*sumCGCGaunt* MultipoleMatrixElelement(rowN, rowl2, colN, coll2, 2 , Z_He);
		}
		Hamiltonian(row, row) += Z_He*MultipoleMatrixElelement(rowN, rowl2, rowN, rowl2, 2 , Z_He);
	}
}

void EigenvalueTableFar(PrincipalQN n, AngNum L) {
	std::stringstream strConsoleIn;
	strConsoleIn << "data/" << L << '_' << n << ".txt"; //create object for filename
	if(fileExists(strConsoleIn.str())) { //check if file exists
		std::cout << "file " << strConsoleIn.str() << " already exists. Skipping calculation" << std::endl;
	}
	else { //calculate if file does not exist
		std::ofstream EigOut(strConsoleIn.str());

		std::cout << "n : " << n << " Total angular momentum (L) : " << L << std::endl;
		std::cout << "Results will be written into file named " << strConsoleIn.str() << std::endl;

		std::vector<StateHlike> ArrayState;
		for (AngNum l2 = 0; l2 < n; ++l2)
			for (AngNum l1 = Diff(l2,L); l1 <= l2+L; ++l1) {
				ArrayState.push_back({n,l1,l2});
			}
		size_t dim = ArrayState.size();
		std::cout << dim << " states" << std::endl;

//	fill matrix
		MatrixXd Hamiltonian;
		HamiltonianFarMatrix(ArrayState,Hamiltonian, L); // calculate Hamiltonian matrix layers
		MatrixXd eigvec;
		VectorXd eigval;

		SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(Hamiltonian); //calculate eigenvalues and eigenvectors
		eigval = eigensolver.eigenvalues();

		unsigned nWork(RNumGrid); // number of work equals 10 times number of grid
		for (unsigned iWork = 0; iWork < nWork; ++iWork) {
			Hamiltonian = MatrixXd::Zero(dim, dim);
			double R(dR*(iWork + 1));

			EigOut << R;
			for (unsigned long long row = 0; row < eigval.rows(); ++row) {
				double E(double(Z_He*Z_He)/(ArrayState[row].n*ArrayState[row].n));
				E += 2.*(Z_He-1.)/R;
				E += eigval(row)/(R*R);
				EigOut << ' ' << -E;
			}
			EigOut << std::endl;
		}
		EigOut.close();
	}
}