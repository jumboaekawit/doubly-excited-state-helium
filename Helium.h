//
// Created by Jumbo on 17/1/2561.
//

#ifndef HELIUM_HELIUM_H
#define HELIUM_HELIUM_H

#include <vector>
#include <valarray>
#include "QuantumAtomic.h"
#include <eigen3/Eigen/Dense>
using namespace Eigen;

#define sqrt2 1.4142135623730950488016887242097
#define Z_He 2

double IntegrateSinSinOverCosSin(FreqNum m, FreqNum n);

double MatPart1(const State &rowState, const State &colState);
double IntegrateYYCYY(const State &rowState, const State &colState, AngZNum rowm1, AngZNum rowm2, AngZNum colm1, AngZNum colm2);
double CGCIntegrateYYCYY(const State &rowState, const State &colState, AngNum L, bool Exchange = false, AngZNum M = 0);
double IntegrateSumM6Y(const StateHlike &rowState, const StateHlike &colState, double R, AngNum L, AngZNum M = 0);

std::size_t HeVecState(std::vector<State> &vs, AngNum Spin, AngNum L, AngNum max_l1, FreqNum max_k, unsigned Part);

void HamiltonianNearMatrix(MatrixXd &M1, MatrixXd &CMatrix, const std::vector<State> &ArrayState, AngNum Spin, AngNum L);

void EigenValueTable(AngNum Spin, AngNum L, AngNum MaxL, FreqNum MaxK, unsigned Part);
void EVV(AngNum Spin, AngNum L, AngNum max_l1, FreqNum MaxK, VectorXd &eigenvalue, MatrixXd& eigenvector, double R);
void DPhi(AngNum Spin, AngNum L, AngNum max_l1, FreqNum MaxK);
void EigenvalueTableFar(PrincipalQN n, AngNum L);

void HamiltonianFarMatrix(const std::vector<StateHlike> &state, MatrixXd &HamiltonianArray, AngNum L, AngZNum M = 0);
void HR3(const std::vector<StateHlike> &state, MatrixXd &Hamiltonian, AngNum L, AngZNum M = 0);

#endif //HELIUM_HELIUM_H