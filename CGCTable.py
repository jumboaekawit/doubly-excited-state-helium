from sympy.physics.wigner import clebsch_gordan
from math import *

maxL=4
maxl1=10


f=open('CGCTable.cpp','w')
f.write('#include <cmath>\n')
f.write('#include <gsl/gsl_sf_coupling.h>\n')
f.write('double CGCTable(int l1, int l2, int L, int m1, int m2, int M) {\n')
#switch m and n so that m >= n
f.write('\tif (m1+m2 != M)\n')
f.write('\t\treturn 0.;\n')
f.write('\tif (abs(m1)>l1 || abs(m2)>l2 || abs(M)>L)\n')
f.write('\t\treturn 0.;\n')
f.write('\tif ( L < abs(l1-l2) || L > l1+l2 )\n')
f.write('\t\treturn 0.;\n')
f.write('\tif (L > ')
f.write(str(maxL))
f.write(' || l1 > ')
f.write(str(maxl1))
f.write(' ) //out of avialable range\n')
f.write('\t\treturn (abs(l1-l2+M)%2 ? 1 : -1)*sqrt(double(2*L+1))*gsl_sf_coupling_3j(2*l1,2*l2,2*L,2*m1,2*m2,-2*M);\n')
f.write('\tswitch(L) {\n')
for L in range(0,maxL+1):
	f.write('\t\tcase ')
	f.write(str(L))
	f.write(':\n')
	f.write('\t\t\tswitch(l1) {\n')
	for l1 in range(0,maxl1+1):
		f.write('\t\t\t\tcase ')
		f.write(str(l1))
		f.write(':\n')
		f.write('\t\t\t\t\tswitch(l2) {\n')
		for l2 in range(abs(L-l1),L+l1+1):
			f.write('\t\t\t\t\t\tcase ')
			f.write(str(l2))
			f.write(':\n')
			f.write('\t\t\t\t\t\t\tswitch(M) {\n')
			for M in range(-L,L+1):
				f.write('\t\t\t\t\t\t\t\tcase ')
				f.write(str(M))
				f.write(':\n')
				f.write('\t\t\t\t\t\t\t\t\tswitch(m1) {\n')
				for m1 in range(-l1,l1+1):
					f.write('\t\t\t\t\t\t\t\t\t\tcase ')
					f.write(str(m1))
					f.write(':\n')
					f.write('\t\t\t\t\t\t\t\t\t\t\treturn ')
					f.write(str(clebsch_gordan(l1,m1,l2,M-m1,L,M).doit().n(8)))
					f.write(';\n')
				f.write('\t\t\t\t\t\t\t\t\t}\n') #end switch(m2)	
			f.write('\t\t\t\t\t\t\t}\n') #end switch(m1)
		f.write('\t\t\t\t\t}\n') #end switch(L)
	f.write('\t\t\t}\n') #end switch(l2)
f.write('\t}\n') #end switch(l1)
f.write('}') #end function
f.close()
print('finish')