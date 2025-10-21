//
// Created by Jumbo on 9/5/2018.
//

#ifndef HELIUM_PHI_H
#define HELIUM_PHI_H

#include "QuantumAtomic.h"
#include <vector>
#include <eigen3/Eigen/Dense>
using namespace Eigen;
#define nAlpha 1000

class Phi {
public:
	AngNum Spin;
	AngNum L;
	AngNum max_l1;
	FreqNum max_k;
	unsigned Part;
	Phi(AngNum SpinIn, AngNum LIn, AngNum max_l1In, FreqNum max_kIn, unsigned PartIn);
	~Phi();
	void Grid(unsigned mu, double R, VectorXd &Phi);
	std::size_t nState;
	VectorXd Energies(double R);
	MatrixXd Eigenvectors(double R);
	VectorXd Eigenvector(unsigned mu, double R);
	void PrintEigenvectors(double R, std::string &&filename);
	std::vector<State> ArrayState;
	void LContrib(double R, std::string &&filename);
	void EigenvectorFlip(VectorXd &EigValOld, MatrixXd &EigVecOld, double ROld, MatrixXd &EigVecNew, double RNew);
	MatrixXd InnerPhiDPhi(VectorXd &EigVal, MatrixXd &EigVec, double R);
	MatrixXd InnerPhiDDPhi(VectorXd &EigVal, MatrixXd &EigVec, double R);

private:
	MatrixXd M1, CMatrix;
};


#endif //HELIUM_PHI_H
