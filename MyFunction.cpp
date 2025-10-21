//
// Created by Jumbo on 30/3/2561.
//
#include "MyFunction.h"
#include <cmath>
#include <fstream>
#include <sstream>
#include <iostream>
#include <sys/stat.h>
#include <string>

static double Power(double x, int n) {
	double mul = 1;
	if (n > 0) {
		for (int i = 0; i < n; ++i)
			mul *= x;
		return mul;
	} else {
		for (int i = 0; i >= n; --i)
			mul *= x;
		return 1./mul;
	}
}

void CSVtoMat(std::string &&filename, MatrixXd &Table) {
//	count row and column
	std::cout << "CSVtoMat() : " << std::endl;

	unsigned nrow(0), ncol(0);

	std::ifstream ifs(filename);
	std::string sLine;
	std::string sElement;
	if (!ifs.is_open()) {
		std::cout << "\tfile " << filename << " not found" << std::endl;
		exit(-1);
	}

	std::cout << "\tdetermining number of row and column of file " << filename << " ...";

	std::getline(ifs, sLine);
	++nrow;
	std::stringstream sss(sLine);
	while (std::getline(sss, sElement, ',')) //count element of the first row
		++ncol;
	while (std::getline(ifs, sLine)) //count row beyond the first
		++nrow;
	std::cout << "done. " << nrow << 'x' << ncol << std::endl;

	Table.resize(nrow, ncol);

	ifs.clear();
	ifs.seekg(0);
//	ifs.close();
//	ifs.open(filename);
	std::cout << "\treading file " << filename << " to vector2D...";
	nrow = 0;
	while (std::getline(ifs, sLine)) {
		sss.clear();
		ncol = 0;
		sss.str(sLine);
		while (std::getline(sss, sElement, ','))
			Table(nrow, ncol++) = strtod(sElement.c_str(), nullptr); //input element with bound check
		++nrow;
	}
	ifs.close();
	std::cout << "done." << std::endl;
}

void CSVtoXYs(std::string &&filename, VectorXd &X, MatrixXd &Ys) {
//	count row and column
	std::cout << "CSVtoXYs() : " << std::endl;

	unsigned nrow(0), ncol(0);

	std::ifstream ifs(filename);
	std::string sLine;
	std::string sElement;
	if (!ifs.is_open()) {
		std::cout << "\tfile " << filename << " not found" << std::endl;
		exit(-1);
	}

	std::cout << "\tdetermining number of row and column of file " << filename << " ...";

	std::getline(ifs, sLine);
	++nrow;
	std::stringstream sss(sLine);
	while (std::getline(sss, sElement, ',')) //count element of the first row
		++ncol;
	while (std::getline(ifs, sLine)) //count row beyond the first
		++nrow;
	std::cout << "done. " << nrow << 'x' << ncol << std::endl;

	X.resize(nrow);
	Ys.resize(nrow, ncol-1);

	ifs.clear();
	ifs.seekg(0);
//	ifs.close();
//	ifs.open(filename);
	std::cout << "\treading file " << filename << " to vector2D...";
	nrow = 0;
	while (std::getline(ifs, sLine)) {
		sss.clear();
		sss.str(sLine);
		//read first element to X
		std::getline(sss, sElement, ',');
		X(nrow) = strtod(sElement.c_str(), nullptr);
		ncol = 0;
		while (std::getline(sss, sElement, ','))
			Ys(nrow, ncol++) = strtod(sElement.c_str(), nullptr); //input element with bound check
		++nrow;
	}
	ifs.close();
	std::cout << "done." << std::endl;
}

unsigned nChoosek( unsigned n, unsigned k )
{
	if (k > n) return 0;
	if (k * 2 > n) k = n-k;
	if (k == 0) return 1;

	unsigned result = n;
	for( int i = 2; i <= k; ++i ) {
		result *= (n-i+1);
		result /= i;
	}
	return result;
}

double FracFact(unsigned numer, unsigned denom) {
	double mul = 1;
	if (numer > denom) {
		for (int i = denom + 1; i <= numer; ++i)
			mul *= i;
		return mul;
	} else {
		for (int i = numer + 1; i <= denom; ++i)
			mul *= i;
		return 1/mul;
	}
}

bool fileExists(const std::string& filename)
{
	struct stat buf;

//	std::cout << "forced to overwrite" << std::endl;
//	return false;
	return stat(filename.c_str(), &buf) != -1;
}

bool SymmatL(MatrixXd &M) { //copy lower triangle to upper triangle
//	std::cout << std::endl << "SymmatL(MatrixXd &M) : " << std::endl;
//	std::cout << "\tM is " << M.rows() << 'x' << M.cols() << std::endl;
	if (M.rows() != M.cols()) {
		std::cerr << "SymmatL() : the matrix is not symmetric ; " << M.rows() << 'x' << M.cols() << std::endl;
		return false;
	}
	else {
		for (long long row = 0; row < M.rows(); ++row) {
			for (long long col = 0; col < row; ++col) {
				M(col, row) = M(row, col);
			}
		}
		return true;
	}
}

bool SymmatU(MatrixXd &M) {
	if (M.rows() != M.cols()) {
		std::cerr << "SymmatU() : the matrix is not symmetric" << std::endl;
		return false;
	}
	else {
		for (unsigned long long row = 0; row < M.rows(); ++row) {
			for (unsigned long long col = row + 1; col < M.cols(); ++col) {
				M(col, row) = M(row, col);
			}
		}
		return true;
	}
}
