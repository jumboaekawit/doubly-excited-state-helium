//
// Created by Jumbo on 9/6/2018.
//

#ifndef HELIUM_PHIFAR_H
#define HELIUM_PHIFAR_H

#include "QuantumAtomic.h"
#include <vector>
#include <valarray>
#include <eigen3/Eigen/Dense>
using namespace Eigen;

#include <string>

#define nAlpha 1000


class PhiFar {
public:
	PhiFar(PrincipalQN n, AngNum LIn);
	~PhiFar();
	void Grid(unsigned mu, double R, VectorXd &PhiGrid);
	void EigvalueTable(double Rmax, long long int nGrid, MatrixXd &EVTable);
	std::size_t nState;
	PrincipalQN n;
	AngNum L;

	VectorXd Eigenvalues();
	VectorXd Energies(double R);

	MatrixXd Eigenvectors(double R);
	VectorXd Eigenvector(unsigned muFar, double R);

	MatrixXd EigenvectorsR3(double R);
	VectorXd EigenvectorR3(unsigned muFar, double R);

	std::vector<StateHlike> ArrayState;
	void PrintEigenvalues(std::string &&filename);
	void PrintHamiltonian(std::string &&filename);
	void PrintEigenvectors(std::string &&filename);
private:
	MatrixXd Hamiltonian;
	MatrixXd HamR3;
};


#endif //HELIUM_PHIFAR_H
