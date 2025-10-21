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
	return (1 if k%2==0 else -1)*comb(2*n - k - 1, k, exact=True)*mul2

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

maxm=200
stepm=10
maxl=10
ISinXCosXList=[]
minSinPow=2
minCosPow=1-maxl
maxSinPow=2+maxl
maxCosPow=4*maxm-3
up=maxCosPow-minCosPow+1
# 4*(maxm-1)+maxl+1

def ISinXCosX(arglist):
	m=arglist[0]
	n=arglist[1]
	if (n > -1) and (m > -1):
		return 0.5*beta((1 + m)/2, (1 + n)/2)*betainc((1 + m)/2, (1 + n)/2, 0.5);
	else:
		return quad(SinXPMCosXPN, 0, pi/4, args=(m,n))[0]


def exactintegrand(arglist):
	m=arglist[0]
	n=arglist[1]
	p=arglist[2]
	ISinXCosXList=arglist[3]
	sum = 0.
	for k in range(0,n):
		for q in range(0,m):
			sum += CoeffA(m, q)*CoeffA(n, k)*ISinXCosXList[up*(2+p-minSinPow) + 2*(n + m - k - q) - 3 - p - minCosPow]
			# sum += CoeffA(m, q)*CoeffA(n, k)*ISinXCosX(2 + p, 2*(n + m - k - q) - 3 - p)
	return sum


import multiprocessing

count=0
for minm in range(1,maxm+1,stepm):
	for m in range(minm,minm+stepm):
		for n in range(2-m%2,m+1,2):
			for l in range(0,maxl+1):
				count+=1

#print(count, 'works')

from collections import deque

if __name__ == '__main__':
	f=open('SinSinSecTanPlusSinSinCscCot.cpp','w')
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
	print(multiprocessing.cpu_count(), 'processors')
	pool = multiprocessing.Pool(processes=multiprocessing.cpu_count())

	print('calculating ISinXCosXList...',end='')
	MN=[]
	for m in range(minSinPow,maxSinPow+1):
		for n in range(minCosPow,maxCosPow+1):
			MN.append([m,n])
	# print('MN has', len(MN), 'elements')
	ISinXCosXList = pool.map(ISinXCosX, MN)
	# print('ISinXCosXList has', len(ISinXCosXList), 'elements')
	print('done')

	for minm in range(1,maxm+1,stepm):
		MNL=[]
		for m in range(minm,minm+stepm):
			for n in range(2-m%2,m+1,2):
				for l in range(0,maxl+1):
					MNL.append([m,n,l,ISinXCosXList])
	 
		print('calculating(',minm,'-',minm+stepm-1,')...',end='')
		result_list = deque(pool.map(exactintegrand, MNL))
		print('done')

		
		print('writing to file...',end='')
		for m in range(minm,minm+stepm):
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
						f.write(str(2*result_list.popleft().real))
					else:
						f.write('0.')
					f.write(';\n')
					# f.write('\t\t\t\t\t\t\tbreak;\n')
				f.write('\t\t\t\t\t}\n') #end switch(m)
			f.write('\t\t\t}\n') #end switch(m)
		print('done')
	f.write('\t}\n') #end switch(m)
	f.write('}') #end function
	f.close()
	pool.close()