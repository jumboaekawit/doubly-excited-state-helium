from scipy import integrate
from scipy.integrate import quad
from scipy.special import comb
from scipy.special import beta
from scipy.special import betainc
from math import *
# from mpmath import *
# mp.dps = 25; mp.pretty = True

def integrand(x, m, n, l):
	multan=1.
	for i in range(l):
		multan *= tan(x)
	return sin(2*m*x)*sin(2*n*x)*multan/cos(x)

def CoeffA(n,k):
	mul2=1.
	for i in range(2*(n - k) - 1):
		mul2 *= 2
	return (1 if k%2==0 else -1)*comb(2*n - k - 1, k, exact=False)*mul2

def SinXPMCosXPN(x,m,n):
	mulSin=1.
	mulCos=1.
	for i in range(m):
		mulSin = mulSin*sin(x)
	if n >= 0:
		for i in range(n):
			mulCos = mulCos*cos(x)
	else:
		for i in range(-n):
			mulCos = mulCos/cos(x)
	return mulSin*mulCos

def ISinXCosX(arglist):
	m=arglist[0]
	n=arglist[1]
	if (n > -1) and (m > -1):
		return 0.5*beta((1 + n)/2, (1 + m)/2)*betainc((1 + n)/2, (1 + m)/2,0.5);
	else:
		return quad(SinXPMCosXPN, 0, pi/4, args=(m,n))[0]

from mpi4py import MPI

comm = MPI.COMM_WORLD
size = comm.Get_size()
rank = comm.Get_rank()

maxm=400
mList=[i for i in range(rank+1,maxm+1,size)]
maxl=5
min2=2
min1=1-maxl
max2=2+maxl
max1=4*maxm-3
up=max1-min1+1


def exactintegrand(arglist):
	m=arglist[0]
	n=arglist[1]
	p=arglist[2]
	ISinXCosXList=arglist[3]
	sum = 0.
	for k in range(0,n):
		for q in range(0,m):
			sum += CoeffA(m, q)*CoeffA(n, k)*ISinXCosXList[up*(2+p-min2) + 2*(n + m - k - q) - 3 - p - min1]
			# sum += CoeffA(m, q)*CoeffA(n, k)*ISinXCosX(2 + p, 2*(n + m - k - q) - 3 - p)
	return sum

#print(count, 'works')



print('calculating ISinXCosXList...',end='')
ISinXCosXList=[]
for m in range(min2,max2+1):
	for n in range(min1,max1+1):
		ISinXCosXList.append(ISinXCosX([m,n]))
print('done')


# for m in mList:
# 	for n in range(2-m%2,m+1,2):
# 		for l in range(0,maxl+1):
# 			result_list.append(exactintegrand([m,n,l,ISinXCosXList]))

for m in mList:
	print('calculating m='+str(m)+'...',end='')
	result_list=[]
	for n in range(2-m%2,m+1,2):
		for l in range(0,maxl+1):
			result_list.append(exactintegrand([m,n,l,ISinXCosXList]))
	print('done')

	print('writing m='+str(m)+'...',end='')
	f=open(('' if m >= 100 else ('0' if m >= 10 else '00'))+str(m)+'.part','w')
	if m==1:
		f.write('#include <iostream>\n')
		f.write('using std::cout;\n')
		f.write('using std::endl;\n')
		f.write('double IntegrateSinSinSecTanPlusSinSinCscCot(int m, int n, int l) {\n')
		#switch m and n so that m >= n
		f.write('\tif ((n + m)%2 != 0)\n')
		f.write('\t\treturn 0.;\n')
		f.write('\tif ( (m > '+str(maxm)+') || (n > '+str(maxm)+') || (l > '+str(maxl)+') )\n')
		f.write('\t\treturn 0.;\n')
		f.write('\tif (n > m) {\n')
		f.write('\t\tunsigned int temp = n;\n')
		f.write('\t\tn = m;\n')
		f.write('\t\tm = temp;\n')
		f.write('\t}\n')
		f.write('\tswitch(m) {\n')
		# f.write('\t\tdefault:\n')
		# f.write('\t\t\tcout << "m is not in available (1-100)" << endl;\n')
		# f.write('\t\t\treturn 0.;\n')
		# f.write('\t\t\tbreak;\n')

	f.write('\t\tcase ')
	f.write(str(m))
	f.write(':\n')
	f.write('\t\t\tswitch(n) {\n')
	# f.write('\t\t\t\tdefault:\n')
	# f.write('\t\t\t\t\tcout << "n is not in available (1-100)" << endl;\n')
	# f.write('\t\t\t\t\treturn 0.;\n')
	for n in range(2-m%2,m+1,2):
		f.write('\t\t\t\tcase ')
		f.write(str(n))
		f.write(':\n')
		f.write('\t\t\t\t\tswitch(l) {\n')
		# f.write('\t\t\t\t\t\tdefault:\n')
		# f.write('\t\t\t\t\t\t\tcout << "l is not in available (1-100)" << endl;\n')
		# f.write('\t\t\t\t\t\t\treturn 0.;\n')
		for l in range(0,maxl+1):
			f.write('\t\t\t\t\t\tcase ')
			f.write(str(l))
			f.write(':\n')
			# f.write('\t\t\t\t\t\t\tcout << ')
			# f.write(str(m)+'<<'+"'|'"+'<<'+str(n)+'<<'+"'|'"+'<<'+str(l))
			# f.write(' << endl;\n')
			f.write('\t\t\t\t\t\t\treturn ')
			if (n+m)%2==0:
				f.write(str(2*result_list.pop(0).real))
			else:
				f.write('0.')
			f.write(';\n')
			# f.write('\t\t\t\t\t\t\tbreak;\n')
		f.write('\t\t\t\t\t}\n') #end switch(m)
	f.write('\t\t\t}\n') #end switch(m)
	print('done')
	if m==maxm:
		f.write('\t}\n') #end switch(m)
		f.write('}') #end function
	f.close()