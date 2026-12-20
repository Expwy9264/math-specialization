from fractions import Fraction
from itertools import combinations
from math import comb
import sys

def elem_sym(vals, kmax):
    # coefficients of prod(1+v t), c[s]=elementary symmetric degree s
    c=[0]*(kmax+1); c[0]=1
    deg=0
    for v in vals:
        deg=min(kmax,deg+1)
        for s in range(deg,0,-1):
            c[s]+=c[s-1]*v
    return c

def det_int(M):
    # Bareiss exact determinant
    n=len(M)
    if n==0: return 1
    A=[row[:] for row in M]
    sign=1; prev=1
    for k in range(n-1):
        if A[k][k]==0:
            piv=None
            for i in range(k+1,n):
                if A[i][k]!=0:
                    piv=i; break
            if piv is None: return 0
            A[k],A[piv]=A[piv],A[k]; sign=-sign
        piv=A[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                A[i][j]=(A[i][j]*piv - A[i][k]*A[k][j])//prev
        prev=piv
        for i in range(k+1,n): A[i][k]=0
    return sign*A[n-1][n-1]

def A_coeff(a, vals):
    if a==0: return 1
    c=elem_sym(vals, a)
    # Toeplitz a x a: row0 c1..ca, row i [0...0,1,c1,...]
    M=[]
    for i in range(a):
        row=[]
        for j in range(a):
            idx=j-i+1
            if idx<0: row.append(0)
            elif idx==0: row.append(1)
            else: row.append(c[idx] if idx<=a else 0)
        M.append(row)
    return det_int(M)

def delta(m,n,r):
    # Hiep formula
    if r<1 or r>n: return 0
    s=n-r
    Cnr=comb(n-r+1,2)
    Cr=comb(r+1,2)
    k=m-Cnr
    l=comb(n+1,2)-m-Cr
    if k<0 or l<0: return 0
    lam=list(range(1,n+1))
    total=Fraction(0,1)
    for I in combinations(range(n), r):
        Iset=set(I)
        Ic=[j for j in range(n) if j not in Iset]
        # variables for J=I and J=Ic
        valsI=[2*lam[i] for i in I]+[lam[i]+lam[j] for i,j in combinations(I,2)]
        valsIc=[2*lam[i] for i in Ic]+[lam[i]+lam[j] for i,j in combinations(Ic,2)]
        AI=A_coeff(k, valsIc) if k>0 else 1
        AL=A_coeff(l, valsI) if l>0 else 1
        T=1
        for i in I:
            for j in Ic:
                T*=lam[j]-lam[i]
        total += Fraction(AI*AL, T)
    res=total if l%2==0 else -total
    assert res.denominator==1, (m,n,r,res)
    return res.numerator

if __name__=='__main__':
    if len(sys.argv)==4:
        print(delta(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])))
    else:
        for n in range(3,7):
            print('n=',n)
            for m in range(1, comb(n+1,2)):
                vals=[]
                for r in range(1,n):
                    d=delta(m,n,r)
                    if d: vals.append((r,d))
                print(m, vals)
