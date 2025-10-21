//
// Created by Jumbo on 30/3/2561.
//

#ifndef HELIUM_MYFUNCTION_H
#define HELIUM_MYFUNCTION_H
#include <string>
#include <vector>
#include <eigen3/Eigen/Dense>
using namespace Eigen;
void CSVtoMat(std::string &&filename, MatrixXd &Table);
void CSVtoXYs(std::string &&filename, VectorXd &X, MatrixXd &Ys);
unsigned nChoosek( unsigned n, unsigned k );
double FracFact(unsigned numer, unsigned denom);
bool fileExists(const std::string& filename);
bool SymmatL(MatrixXd &M);
bool SymmatU(MatrixXd &M);
#define Abs(a) ( (a) > 0 ? (a) : (-(a)))
#define Diff(a,b) ( (a) > (b) ? ((a)-(b)) : ((b)-(a)))
#define PlusMinus(n) ((Abs(n))%2==0 ? 1 : -1)
#define PlusMinusDiff(n,m) ((Diff(n,m))%2==0 ? 1 : -1)
#define Max(a,b) ( (a) > (b) ? (a) : (b))
#define Min(a,b) ( (a) < (b) ? (a) : (b))
#define Max3(a,b,c) Max(a,Max(b,c))
#define Min3(a,b,c) Min(a,Min(b,c))
#endif //HELIUM_MYFUNCTION_H
