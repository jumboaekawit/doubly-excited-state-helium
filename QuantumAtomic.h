//
// Created by Jumbo on 3/5/2561.
//

#ifndef HELIUM_QUANTUMATOMIC_H
#define HELIUM_QUANTUMATOMIC_H

typedef int FreqNum;
typedef int AngNum;
typedef int AngZNum;
typedef unsigned PrincipalQN;

struct StateHlike{
	PrincipalQN n;
	AngNum l1;
	AngNum l2;
};

struct State{
	FreqNum k;
	AngNum l1;
	AngNum l2;
};

double MultipoleMatrixElelement(PrincipalQN na, AngNum la, PrincipalQN nb, AngNum lb, AngNum lpole, unsigned Z);
//#define ClebschGordan(l1, l2, m1, m2, L, M) (Abs(m1) > (l1) || Abs(m2) > (l2) || Abs(M) > (L) ? 0. : PlusMinus(l1-l2+M)*sqrt(2*L+1)*gsl_sf_coupling_3j(2*(l1),2*(l2),2*(L),2*(m1),2*(m2),-2*(M)))
double CGC(int l1, int m1, int l2, int m2, int L, int M);
double Gaunt(AngNum la, AngZNum ma, AngNum lb, AngZNum mb, AngNum lc, AngZNum mc);

#endif //HELIUM_QUANTUMATOMIC_H
