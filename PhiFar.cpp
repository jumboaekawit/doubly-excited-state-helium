//
// Created by Jumbo on 9/6/2018.
//

#include "PhiFar.h"
#include "MyFunction.h"
#include "Helium.h"
#include <boost/math/special_functions/laguerre.hpp>
#include <boost/math/special_functions/spherical_harmonic.hpp>
#include <gsl/gsl_sf_coulomb.h>
#include <gsl/gsl_errno.h>
#include <eigen3/Eigen/Dense>
using namespace Eigen;

#include <fstream>
#include <string>

PhiFar::PhiFar(PrincipalQN nIn, AngNum LIn) : n(nIn), L(LIn) {
	ArrayState.resize(0);
	for (AngNum l2 = 0; l2 < n; ++l2)
		for (AngNum l1 = Diff(l2,L); l1 <= l2+L; ++l1) {
			ArrayState.push_back({n,l1,l2});
		}
	nState = ArrayState.size();
	HamiltonianFarMatrix(ArrayState,Hamiltonian, L); // calculate Hamiltonian matrix of 1/R^2
	HR3(ArrayState, HamR3, L);
	gsl_set_error_handler_off();
}

PhiFar::~PhiFar() = default;

void PhiFar::Grid(unsigned mu, double R, VectorXd &PhiGrid) {
	MatrixXd eigvec;
	//calculate eigenvalues and eigenvectors
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(Hamiltonian);
	eigvec = eigensolver.eigenvectors();

	PhiGrid = VectorXd::Zero(nAlpha);
	VectorXd rRnl2(nAlpha);

	gsl_sf_result result;
	for(std::size_t iState = 0; iState < nState; ++iState) {
		AngNum l1(ArrayState[iState].l1);
		AngNum l2(ArrayState[iState].l2);
//		#pragma omp parallel for schedule(guided)
		for (unsigned iAlpha = 0; iAlpha < nAlpha; ++iAlpha) {
			double rho = R*M_PI_4*iAlpha/nAlpha;
			if (gsl_sf_hydrogenicR_e(n, l2, Z_He, rho, &result) == 0)
				rRnl2(iAlpha) = rho * result.val;
			else
				rRnl2(iAlpha) = 0;
		}

		double YY(0);
		for (AngZNum m1 = -l1; m1 <= l1; ++m1) {
			for (AngZNum m2 = -l2; m2 <= l2; ++m2) {
				YY += CGC(l1, m1, l2, m2, L, 0) * boost::math::spherical_harmonic_r(l1, m1, 0, 0.) * boost::math::spherical_harmonic_r(l2, m2, 0, 0.);
			}
		}

		PhiGrid += eigvec(iState, mu) * rRnl2 * YY;
	}
	PhiGrid *= sqrt(R);
//	gsl_set_error_handler(NULL);
}

void PhiFar::EigvalueTable(double Rmax, long long int nGrid, MatrixXd &EVTable) {
	VectorXd eigval;
	EVTable.resize(nGrid, nState);

	SelfAdjointEigenSolver<MatrixXd> eigensolver;
//	std::cout << "PhiFar::EigvalueTable()" << std::endl;
	for (unsigned iGrid = 0; iGrid < nGrid; ++iGrid) {
//		std::cout << "\tGrid number" << std::endl;
//		std::cout << '\t' << iGrid << std::endl;
		double R( double(iGrid+1)*Rmax/double(nGrid));
		eigensolver = SelfAdjointEigenSolver<MatrixXd>(Hamiltonian);
		EVTable.row(iGrid) = -eigensolver.eigenvalues().transpose()/(R*R);
		EVTable.row(iGrid) -= (2.*(Z_He-1.)/R)*VectorXd::Ones(nState);
	}
	EVTable -= (double(Z_He*Z_He)/double(n*n))*MatrixXd::Ones(nGrid, nState);
}

VectorXd PhiFar::Eigenvalues() {
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(Hamiltonian);
	return eigensolver.eigenvalues();
}

VectorXd PhiFar::Energies(double R) {
	VectorXd E = VectorXd::Ones(nState) * (-double(Z_He*Z_He)/double(n*n) - 2.*double(Z_He-1)/R);
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(Hamiltonian);
	return E - eigensolver.eigenvalues()/(R*R);
}

MatrixXd PhiFar::Eigenvectors(double R) {
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(Hamiltonian);
	return eigensolver.eigenvectors();
}

VectorXd PhiFar::Eigenvector(unsigned muFar, double R) {
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(Hamiltonian);
	return eigensolver.eigenvectors().col(muFar);
}

MatrixXd PhiFar::EigenvectorsR3(double R) {
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(Hamiltonian + HamR3/R);
	return eigensolver.eigenvectors();
}

VectorXd PhiFar::EigenvectorR3(unsigned muFar, double R) {
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(Hamiltonian + HamR3/R);
	return eigensolver.eigenvectors().col(muFar);
}


void PhiFar::PrintEigenvalues(std::string &&filename) {
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(Hamiltonian);
	std::ofstream ofs(filename);
	for(unsigned i = 0; i < nState; ++i)
		ofs << eigensolver.eigenvalues()(i) << std::endl;
	ofs.close();
}

void PhiFar::PrintHamiltonian(std::string &&filename) {
	std::ofstream ofs(filename);
	for(unsigned row = 0; row < nState; ++row) {
		for(unsigned col = 0; col < nState; ++col)
			ofs << Hamiltonian(row,col) << ' ';
		ofs << std::endl;
	}
	ofs.close();

//	ofs.open("R3_"+filename);
//	for(unsigned row = 0; row < nState; ++row) {
//		for(unsigned col = 0; col < nState; ++col)
//			ofs << HamR3(row,col) << ' ';
//		ofs << std::endl;
//	}
	ofs.close();
}

void PhiFar::PrintEigenvectors(std::string &&filename) {
	SelfAdjointEigenSolver<MatrixXd> eigensolver = SelfAdjointEigenSolver<MatrixXd>(Hamiltonian);
	MatrixXd eval = eigensolver.eigenvectors();
	std::ofstream ofs(filename);
	for(unsigned row = 0; row < nState; ++row) {
		for(unsigned col = 0; col < nState; ++col)
			ofs << eval(row,col) << ",";
		ofs << std::endl;
	}
	ofs.close();
}
