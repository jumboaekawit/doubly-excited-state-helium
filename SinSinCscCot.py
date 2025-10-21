from scipy import integrate
from scipy.integrate import quad
from math import *
def integrand(x, a, b, c):
	return sin(2*a*x)*sin(2*b*x)/sin(x)/tan(x)**c

maxm=50
maxl=50
def PM(n,m):
	if (n+m)%2==0:
		return 1
	else:
		return -1

f=open('SinSinCscCot.cpp','w')
f.write('#include <iostream>\n')
f.write('using std::cout;\n')
f.write('using std::endl;\n')
f.write('double IntegrateSinSinCscCot(int m, int n, int l) {\n')
#switch m and n so that m >= n
f.write('\tif (n > m) {\n')
f.write('\t\tunsigned int temp = n;\n')
f.write('\t\tn = m;\n')
f.write('\t\tm = temp;\n')
f.write('\t}\n')
f.write('\tswitch(m) {\n')
f.write('\t\tdefault:\n')
f.write('\t\t\tcout << "m is not in available (1-100)" << endl;\n')
f.write('\t\t\treturn 0.;\n')
# f.write('\t\t\tbreak;\n')
for m in range(1,maxm+1):
	f.write('\t\tcase ')
	f.write(str(m))
	f.write(':\n')
	f.write('\t\t\tswitch(n) {\n')
	f.write('\t\t\t\tdefault:\n')
	f.write('\t\t\t\t\tcout << "n is not in available (1-100)" << endl;\n')
	# f.write('\t\t\t\t\treturn 0.;\n')
	f.write('\t\t\t\t\treturn 0.;\n')
	for n in range(1,m+1):
		f.write('\t\t\t\tcase ')
		f.write(str(n))
		f.write(':\n')
		f.write('\t\t\t\t\tswitch(l) {\n')
		f.write('\t\t\t\t\t\tdefault:\n')
		f.write('\t\t\t\t\t\t\tcout << "l is not in available (1-100)" << endl;\n')
		f.write('\t\t\t\t\t\t\treturn 0.;\n')
		# f.write('\t\t\t\t\t\t\tbreak;\n')
		for l in range(0,maxl+1):
			f.write('\t\t\t\t\t\tcase ')
			f.write(str(l))
			f.write(':\n')
			# f.write('\t\t\t\t\t\t\tcout << ')
			# f.write(str(m)+'<<'+"'|'"+'<<'+str(n)+'<<'+"'|'"+'<<'+str(l))
			# f.write(' << endl;\n')
			f.write('\t\t\t\t\t\t\treturn ')
			f.write(str(PM(n,m)*quad(integrand, pi/4, pi/2, args=(m,n,l))[0]))
			f.write(';\n')
			# f.write('\t\t\t\t\t\t\tbreak;\n')
		f.write('\t\t\t\t\t}\n') #end switch(m)
	f.write('\t\t\t}\n') #end switch(m)
f.write('\t}\n') #end switch(m)
f.write('}') #end function
f.close()