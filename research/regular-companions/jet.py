from math import prod
def value(a,x):return sum(z*x**j for j,z in enumerate(a))
def derivative(a,x):return sum(j*z*x**(j-1) for j,z in enumerate(a) if j)
def log_direction(roots,x0,y0,p,n,ij=(0,1)):
    from math import comb
    m=p*p
    w1,w2=[roots[i]for i in ij]
    assert prod(x0-r for r in roots)==y0*y0 and y0%p
    assert len({r%p for r in roots})==5
    def mul(a,b):
        out=[0]*(len(a)+len(b)-1)
        for i,z in enumerate(a):
            for j,w in enumerate(b):out[i+j]+=z*w
        return [z%m for z in out]
    f=[1]
    for r in roots:f=mul(f,[x0-r,1])
    y=[y0%m]
    for k in range(1,n):
        z=f[k] if k<len(f)else 0
        y.append((z-sum(y[j]*y[k-j]for j in range(1,k)))*pow(2*y0,-1,m)%m)
    assert mul(y,y)[:n]==(f+[0]*n)[:n]
    k=(n+4)//2
    A=[[comb(j,i)*x0**(j-i)%m if i<=j else 0 for i in range(n)]for j in range(k+1)]
    B=[mul(a,y)[:n]for a in A[:k-2]]
    M=[list(row)for row in zip(*(A+B))]
    for w in (w1,w2):M.append([pow(w,j,m) for j in range(k+1)]+[0]*(k-2))
    assert len(M)==n+2 and len(M[0])==n+3
    M.append([int(j==k)for j in range(n+3)])
    for i,row in enumerate(M):row.append(int(i==n+2))
    for j in range(len(M)):
        r=next(i for i in range(j,len(M))if M[i][j]%p)
        M[j],M[r]=M[r],M[j]
        c=pow(M[j][j],-1,m)
        M[j]=[v*c%m for v in M[j]]
        for i in range(len(M)):
            if i!=j:M[i]=[(v-M[i][j]*w)%m for v,w in zip(M[i],M[j])]
    sol=[r[-1]for r in M]
    a,b=sol[:k+1],sol[k+1:]
    assert a[k]==1 and all((value(a,w)%m==0 and value(b,w)%p==0 and derivative(a,w)%p)for w in (w1,w2))
    c=[value(b,w)//p*pow(derivative(a,w),-1,p)%p for w in (w1,w2)]
    v=sum(c)%p; z=sum(d*w for d,w in zip(c,[w1,w2]))%p
    assert (z-v*x0)%p
    return a,b,c,(v,z),(z-v*x0)%p
if __name__=='__main__':
 for r,x,y,p,n in [((0,1560,1638,2730,8190),1690,8788000,11,14),((0,1134,1386,2058,3402),1458,6298560,17,10)]:
  print(log_direction(r,x,y,p,n))
