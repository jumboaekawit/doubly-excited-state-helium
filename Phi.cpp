//
// Created by Jumbo on 9/5/2018.
//

#include "Phi.h"
#include "Helium.h"
#include "MyFunction.h"
#include <boost/math/special_functions/spherical_harmonic.hpp>
#include <chrono>
#include <iostream>
#include <fstream>
#include <boost/math/special_functions/sin_pi.hpp>

Phi::Phi(AngNum SpinIn, AngNum LIn, AngNum max_l1In, FreqNum max_kIn, unsigned PartIn) : Spin(SpinIn), L(LIn), max_l1(max_l1In), max_k(max_kIn), Part(PartIn){
	nState = HeVecState(ArrayState, Spin, L, max_l1, max_k, Part);
	std::cout << "done" << std::endl;
	std::cout << nState << " states" << std::endl;

	std::chrono::high_resolution_clock::time_point tic;
	std::chrono::duration<double> toc;

	std::stringstream ssFileName;
	std::stringstream ssFolderName;
	ssFileName << Spin << '_' << L << '_' << max_l1 << '_' << max_k << '_' << Part << ".txt";
	ssFolderName << Spin << '_' << L << '_' << max_l1 << '_' << max_k << '_' << Part;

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

/*		std::cout << "rescaling...";
		for(std::size_t i = 0; i < nState; ++i) {
			M1.row(i) *= (ArrayState[i].l2 < ArrayState[i].l1 ? sqrt2 : 1);
			CMatrix.row(i) *= (ArrayState[i].l2 < ArrayState[i].l1 ? sqrt2 : 1);
			M1.col(i) *= (ArrayState[i].l2 < ArrayState[i].l1 ? std::sqrt(0.5) : 1);
			CMatrix.col(i) *= (ArrayState[i].l2 < ArrayState[i].l1 ? std::sqrt(0.5) : 1);
		}
		std::cout << "done" << std::endl;*/

	} else {
		std::cout << "no cache found, please run EigenValueTable() first" << std::endl;
		exit(-2);
	}

	//delete states
	// multiply all by 4/M_PI
	M1 *= -4/M_PI;
	CMatrix *= -4/M_PI;
}

Phi::~Phi() = default;

void Phi::Grid(unsigned mu, double R, VectorXd &Phi) {
//	std::cout << "Phi::Grid(unsigned mu, double R, VectorXd &Phi) : ";
//	std::cout << "\tGetting wave function grid at mu = " << mu << ", R = " << R << "...";

	const double a(M_PI_4);


	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(M1 + R*CMatrix);
	MatrixXd eigvec(eigensolver.eigenvectors());

//	unconstrain eigenvector
	VectorXd M01(VectorXd::Zero(nState));
	for(std::size_t i = 0; i < nState; ++i)
		M01(i) = (ArrayState[i].l2 < ArrayState[i].l1 ? sqrt2 : 1);

	eigvec = M01.asDiagonal()*eigvec;
	eigvec.colwise().normalize();
	eigvec = M01.cwiseInverse().asDiagonal()*eigvec;
	VectorXd gl1l2(nAlpha);
	Phi = VectorXd::Zero(nAlpha);
	for(std::size_t iState = 0; iState < nState; ++iState) {
		AngNum l1(ArrayState[iState].l1);
		AngNum l2(ArrayState[iState].l2);
		FreqNum k(ArrayState[iState].k);
//		#pragma omp parallel for schedule(guided)
		for(unsigned iAlpha = 0; iAlpha < nAlpha; ++iAlpha) {
			double alpha(a*iAlpha/nAlpha);
			gl1l2(iAlpha) = std::sin(2.*k*alpha);

		}

		double YY(0);
		for(AngZNum m1 = -l1; m1 <= l1; ++m1)
			for(AngZNum m2 = -l2; m2 <= l2; ++m2) {
				YY += CGC(l1, m1, l2, m2, L, 0)*boost::math::spherical_harmonic_r(l1, m1, 0, 0)*boost::math::spherical_harmonic_r(l2, m2, 0, 0);
			}
		Phi += eigvec(iState, mu) * gl1l2 * YY;

		if(ArrayState[iState].l2 < ArrayState[iState].l1) {
			YY = 0.;
			for(AngZNum m1 = -l1; m1 <= l1; ++m1)
				for(AngZNum m2 = -l2; m2 <= l2; ++m2) {
					YY += -PlusMinus(Spin + l1 + l2 + k - L)*CGC(l2, m2, l1, m1, L, 0)*boost::math::spherical_harmonic_r(l2, m2, 0, 0)*boost::math::spherical_harmonic_r(l1, m1, 0, 0);
				}
			Phi += eigvec(iState, mu) * gl1l2 * YY;
		}
	}
	Phi *= std::sqrt(2/a); //normalize
//	std::cout << "done" << std::endl;
}

VectorXd Phi::Energies(double R) {
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(M1 + R*CMatrix);
	return eigensolver.eigenvalues()/(R*R);
}

MatrixXd Phi::Eigenvectors(double R) {
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(M1 + R*CMatrix);
	return eigensolver.eigenvectors();
}

VectorXd Phi::Eigenvector(unsigned mu, double R) {
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(M1 + R*CMatrix);
	return eigensolver.eigenvectors().col(mu);
}

void Phi::PrintEigenvectors(double R, std::string &&filename) {
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(M1 + R*CMatrix);
	std::ofstream ofs(filename);
	MatrixXd eigvec(eigensolver.eigenvectors());
	for(unsigned row = 0; row < nState; ++row) {
		ofs << ArrayState[row].l1 << ',' << ArrayState[row].l2 << ',' << ArrayState[row].k;
		for(unsigned col = 0; col < nState; ++col)
			ofs << ',' << eigvec(row,col);
		ofs << std::endl;
	}
	ofs.close();
}

void Phi::LContrib(double R, std::string &&filename) {
	std::ofstream ofs(filename);
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(M1 + R*CMatrix);
	MatrixXd eigvec(eigensolver.eigenvectors());
	//normalize without constrain
	VectorXd M01(VectorXd::Zero(nState));
	for(std::size_t i = 0; i < nState; ++i)
		M01(i) = (ArrayState[i].l2 < ArrayState[i].l1 ? sqrt2 : 1);

	eigvec = M01.asDiagonal()*eigvec;
	eigvec.colwise().normalize();
	eigvec = M01.cwiseInverse().asDiagonal()*eigvec;

	AngNum l1head(ArrayState[0].l1), l2head(ArrayState[0].l2);
	std::size_t head(0);
	for (std::size_t iState = 0; iState < nState; ++iState) {
//		AngNum l1(ArrayState[iState].l1), l2(ArrayState[iState].l2);
		// scanning l1 and l2, then mark the transition
		if(ArrayState[iState].l1!=ArrayState[head].l1 || ArrayState[iState].l2!=ArrayState[head].l2 || iState+1==nState) {
			//write l1 and l2
			ofs << ArrayState[head].l1 << ' ' << ArrayState[head].l2 << ' ';

			//iterate through each column
			for(std::size_t col = 0; col < nState; ++col) {
				double sum = 0;
				//iterate through each row
				for(std::size_t row = head; row < iState; ++row) {
					if (ArrayState[row].l1 != ArrayState[row].l2)
						sum += 2.*eigvec(row,col)*eigvec(row,col);
					else
						sum += eigvec(row,col)*eigvec(row,col);
				}
				ofs << sum << ' ';
			}
			ofs << std::endl;
			head = iState;
		}
	}
	ofs.close();
}

void Phi::EigenvectorFlip(VectorXd &EigValOld, MatrixXd &EigVecOld, double ROld, MatrixXd &EigVecNew, double RNew) {
	//	check eigenvalue flipping, assuming each from iProcs are from slightly different R
	MatrixXd XtMX = EigVecOld.transpose()*CMatrix*EigVecOld;
	for (unsigned row = 0; row < nState; ++row) {
		for(unsigned col = 0; col < row; ++col) { //lower half
			XtMX(row,col) /= ( EigValOld(col)-EigValOld(row) );
		}
		XtMX(row,row) = 0; //diagonal element
		for(unsigned col = row+1; col < nState; ++col) {//upper half
			XtMX(row,col) /= ( EigValOld(col)-EigValOld(row) );
		}
	}
	double dR(RNew-ROld);

	MatrixXd EigVecNumerical = EigVecOld+ dR*(EigVecOld*XtMX); //approximate eigenvector from eigvec_old and its derivative

	for(unsigned mu = 0; mu < nState; ++mu) {//check direction and flip
		double Proj(EigVecNew.col(mu).dot(EigVecNumerical.col(mu)));
		if (Proj < -0.7)
			EigVecNew.col(mu) *= -1;
		if (Proj*Proj < 0.5) {
			std::cout << "EigenvectorFlip() :" << std::endl;
			std::cout << "\tprojection of mu = " << mu << " around " << ROld << '-' << RNew << " is quite small, please check." << std::endl;
		}
	}
//	finish checking eigenvalue flip
}

MatrixXd Phi::InnerPhiDPhi(VectorXd &EigVal, MatrixXd &EigVec, double R) {
	MatrixXd XtMX = EigVec.transpose()*CMatrix*EigVec;
	for (unsigned row = 0; row < nState; ++row) {
		for(unsigned col = 0; col < row; ++col) { //lower half
			XtMX(row,col) /= ( EigVal(col)-EigVal(row) );
		}
		XtMX(row,row) = 0; //diagonal element
		for(unsigned col = row+1; col < nState; ++col) {//upper half
			XtMX(row,col) /= ( EigVal(col)-EigVal(row) );
		}
	}
	return XtMX;
}