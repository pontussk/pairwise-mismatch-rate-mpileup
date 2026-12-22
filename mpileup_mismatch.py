import sys
import random
import math
from math import sqrt

from optparse import OptionParser

usage = "usage: %prog [options] arg1 arg2"
parser = OptionParser(usage=usage)
parser.add_option("-b", "--baseline", action="store", type="float", dest="baseline",help="baseline",default=0.161)
parser.add_option("--chromblocks", action="store_true", dest="chromblocks",help="chromblocks",default=False)
(options, args) = parser.parse_args()

baseline=float(options.baseline)/2

nucleotides=['A','C','T','G']
def basefun(ref,inp):
	string =''
	for thebase in inp:
		if thebase.isalpha() and thebase.upper() in nucleotides:
			string += thebase.upper()
		else:
			if thebase in ['.',',']:
				string += ref
	return string

weights=[]
vals=[]

t_list=[]
n_list=[]
choice_list=[]

okchrs=[str(i) for i in range(1,23)]

currentchrom=0
mmatch=0
mismatch=0
blockmatch=0
blockmismatch=0
for line in sys.stdin:
	newline =''
	col=line.split()
	chromosome=col[0]
	if chromosome not in okchrs:continue
	chromosome=int(chromosome)

	if len(col) <7: continue
	position=int(col[1])
	refbase=col[2]
	depth=col[3]
	depth2=col[6]
	if '*' in depth or '*' in depth2: continue
	if refbase =='N' or int(depth) <1 or int(depth2) <1:continue
	pileup=basefun(refbase,col[4])
	pileup2=basefun(refbase,col[7])

		
	if len(pileup) < 1:continue
	if len(pileup2) < 1:continue
	pileup=random.sample(pileup,1)
	pileup2=random.sample(pileup2,1)

	
	fullpileup=pileup+pileup2
	if 'C' in fullpileup and 'T' in fullpileup:continue
	if 'G' in fullpileup and 'A' in fullpileup:continue	
	
	if pileup[0] != pileup2[0]:
		t=1.0
		#print '1',line.rstrip('\n')
	elif pileup[0] == pileup2[0]:
		t=0.0
		#print '0',line.rstrip('\n')
	
	n=1.0
	#print pileup,pileup2,t
	t_list.append(t)
	n_list.append(n)
	
	choice_list.append((chromosome,position,t,n))



########################################################

lenmain=len(t_list)
sumt_main=sum(t_list)
sumn_main=sum(n_list)

num_SNPs=len(t_list)

try:
	Dp_main = sum(t_list) / sum(n_list)
except ZeroDivisionError:
	print 'NA','\t','NA','\t',num_SNPs
	exit(0)

if num_SNPs <50:
	print 'NA','\t','NA','\t',num_SNPs
	exit(0)
	



block_size=5000000

mjlist=[]
t_list_b= []
n_list_b= []

t_list_copy=t_list
n_list_copy=n_list
jackknife_Dp=[]
jackknife_D=[]
jackknife_E=[]
current_chromosome = 0
blockcount = 0

bcounter=0
for line in choice_list:
	col=line
	chromosome = int(col[0])
	position = int(col[1])

	t = col[2]
	n = col[3]
	bcounter+=1
	if bcounter==1:
		prev_position=position
		#current_chromosome=chromosome
		blockstartindex=bcounter
	t_list_b.append(t)
	n_list_b.append(n)

	if options.chromblocks:
		if chromosome != current_chromosome:
			sumt=sumt_main - sum(t_list_b)
			sumn=sumn_main- sum(n_list_b)
				
			mjlist.append(len(t_list_b))
		                       
			D_pop =sumt / sumn
			jackknife_Dp.append(D_pop)
			t_list_b=[]
			n_list_b =[]
			current_chromosome = chromosome
			prev_position= 0
			continue
	else: #basepair blocks
		if chromosome != current_chromosome:
		
			if True:
				sumt=sumt_main - sum(t_list_b)
				sumn=sumn_main- sum(n_list_b)
				
				mjlist.append(len(t_list_b))
		                       
				D_pop =sumt / sumn
				jackknife_Dp.append(D_pop)
			t_list_b=[]
			n_list_b =[]
			current_chromosome = chromosome
			prev_position= 0
			continue
		elif position > (prev_position+block_size):
			

			
			sumt=sumt_main- sum(t_list_b)
			sumn=sumn_main- sum(n_list_b)

			D_pop =sumt / sumn
			mjlist.append(len(t_list_b))
		                       

			jackknife_Dp.append(D_pop)

			t_list_b=[]
			n_list_b =[]
			prev_position=position

noweighting=False

if noweighting:    
	n_groups=float(len(jackknife_Dp))      
	pseudovalues=[]
	for j in jackknife_Dp:
		pseudovalues.append( float((n_groups*Dp_main - (n_groups -1.0)*j)) )
	jackknife_estimate = float(sum(pseudovalues)) / n_groups

	sum_list=[]
	for f in pseudovalues:
		sum_list.append(float(f-jackknife_estimate)**2)

	Dp_SE= sqrt(  sum( sum_list ) / (n_groups*(n_groups-1.0))  )            
	
else:
	n_groups=float(len(jackknife_Dp))
	
	pseudovalues=[]
	for m,Dj in zip(mjlist,jackknife_Dp):
		pseudovalues.append(  ((num_SNPs-m) * Dj)/num_SNPs )
	jackknife_estimate = n_groups*Dp_main - float(sum(pseudovalues))
	
	#print jackknife_estimate
	jvallist=[]
	for mj,Dj in zip(mjlist,jackknife_Dp):
		hj=num_SNPs/mj
		thetaminusj=Dj
		tj=hj*Dp_main-(hj-1.0)*thetaminusj
		
		jval=((tj-jackknife_estimate)**2) / (hj-1.0)
		jvallist.append(jval)
	Dp_SE=sum(jvallist)/n_groups
	Dp_SE= sqrt(Dp_SE )


if False: #old approach
	#baseline=0.04
	p0=Dp_main/baseline
	p0_upper=(Dp_main+Dp_SE*1.96)/baseline
	p0_lower=(Dp_main-Dp_SE*1.96)/baseline
	if p0_lower>0.90625: #Thresholds from READ paper
		call='unrelated'
	elif 0.90625>p0_upper and p0_lower > 0.8125:
		call='2nd_degree'
	elif 0.8125>p0_upper and p0_lower > 0.625:
		call='1st_degree'
	elif 0.625>p0_upper:
		call='identical'
	elif 0.625>p0_upper:
		call='at_least_1st_degree'
	elif 0.90625>p0_upper:
		call='at_least_2nd_degree'
	elif p0_lower>0.8125:
		call='at_most_2nd_degree'
	elif p0_lower>0.625:
		call='at_most_1st_degree'
	else:
		call='uncertain'
		
		
if True: 
	#baseline=0.04
	p0=Dp_main/baseline
	r_hat=1-((Dp_main-baseline)/baseline)
	r_lower=1-(((Dp_main-Dp_SE*1.96-baseline))/baseline)
	r_upper=1-(((Dp_main+Dp_SE*1.96-baseline))/baseline)
	r_SE= r_hat -   (1-(((Dp_main+Dp_SE*1-baseline))/baseline))
	
	Z_unrelated=r_hat/r_SE
	


print Dp_main,'\t',Dp_SE,'\t',num_SNPs,'\t',r_hat,'\t',r_SE,'\t',r_lower,'\t',r_upper,'\t',Z_unrelated



exit(0)
