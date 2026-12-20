"""Alternative bank chosen from noiseless design targets. Never fitted to observed data."""
from lisa import (np, csv, pi, H100, log, sqrt, logsumexp, Path, detector, experiments,
                  metrics, scale_bf, location, REGIMES, BREAK, bpl)
from scipy.special import zeta
from scipy.optimize import minimize
import sys

def optimized(f,s,D,M,V):
    # Choose new shapes by maximizing the positive-ray fit in the projected metric.
    # Amplitude and location are re-integrated independently in the BF evaluation.
    lf=np.log(f)
    def fun(x):
        a,b,d,l=x
        y=lf-l
        z=np.logaddexp(0,y/d)-np.log(2.)
        logS=a*y+(b-a)*d*z
        S=np.exp(logS-np.max(logS))
        m=M@S
        projected=D*S-m@M
        norm=S@projected
        overlap=S@V
        if overlap<=0:
            return 0.,np.zeros(4)
        g=overlap/norm
        jac=np.array([y-d*z,d*z,(b-a)*(z-y/d/(1+np.exp(-y/d))),
                      -a-(b-a)/(1+np.exp(-y/d))])
        return -overlap*g,jac@(2*g*(g*projected-V)*S)
    best=min((minimize(fun,[a,b,d,log(s)],jac=True,method='L-BFGS-B',
                       bounds=[(-10,10),(-10,10),(.1,10),(-6*log(10),0)],
                       options={'ftol':1e-14,'gtol':1e-9,'maxiter':250})
              for a,b,d in [(1,-3,.25),(3,-3,1.),(2.,-2.,.5)]),key=lambda o:o.fun)
    return best.x,-best.fun

def harmonics(N,s):
    # Sum j^(-s), exact for the first 64, integrate the remainder using Euler-Maclaurin.
    a=64.
    start=np.sum(np.arange(1,65,dtype=float)**(-s))
    assert np.min(N)>=a
    def em(n):
        return (n**(1-s)/(1-s)+n**(-s)/2-s*n**(-s-1)/12+
                s*(s+1)*(s+2)*n**(-s-3)/720)
    return start+em(N)-em(a)

def strings(f,tension,frac):
    # Small-loop spectrum of 2405.03740, after Eq. A.16, held fixed in shape.
    h=.68
    Om=.31; Or=9.2e-5
    H0=h*H100
    em=frac*.625/.271
    fmin=2*H0*sqrt(Om)/((2/3)*50*tension*em)
    N=np.floor(f/fmin)
    q=4/3
    base=64*pi/3*tension*Or*5.4
    matter=54*pi*H0*Om**1.5*.39/(em*50*zeta(q)*f)
    shape=base+matter*(harmonics(N,q-1)-(fmin/f)*harmonics(N,q-2))
    return shape/np.interp(.001,f,shape)

def main(key):
    n,nx,sub,years,geo,width=REGIMES[key]
    f,N,U,W=detector(n,years,geo,width)
    truth,T,bank=experiments(f)
    D,M,V,rho=metrics(T,N,U,W)
    path=Path('tables')
    rows=list(csv.DictReader((path/(key+'.csv')).open()))
    designs=[i for i,v in enumerate(csv.DictReader((path/'base.csv').open())) if int(v['decisive'])]
    fp=np.logspace(*BREAK,nx+1)
    if key=='base':
        with (path/'design.csv').open('w',newline='') as out:
            writer=csv.writer(out,lineterminator='\n')
            writer.writerow('zero_based_point left right delta log_Hz squared_mismatch'.split())
            for i in designs:
                x,fit=optimized(f,truth[i][5],D[i],M[i],V[i])
                writer.writerow([i,*x,max(0,rho[i]-fit)])
    params=list(csv.DictReader((path/'design.csv').open()))
    def score(S):
        mm=(M.reshape(-1,n)@S).reshape(len(T),4,-1)
        g=D@(S*S)-np.einsum('ijk,ijk->ik',mm,mm)
        return scale_bf(g,V@S)
    test=[]
    for a in params:
        S=bpl(f[None,:]/fp[:,None],*[float(a[x]) for x in ('left','right','delta')]).T.copy()
        test.append(location(score(S),sub))
    targeted=logsumexp(test,axis=0)-log(len(test))
    s=np.stack([strings(f,m,u) for m in (1e-11,1e-10,1e-9) for u in (.3,.9)],axis=1)
    st=logsumexp(score(s),axis=1)-log(s.shape[1])
    with (path/('stress_'+key+'.csv')).open('w',newline='') as out:
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow('point logBF_targeted logBF_strings logBF_inflation_mix conservative_gap decisive'.split())
        passed=[]
        for i,row in enumerate(rows):
            z=float(row['logBF_null'])
            original=float(row['logBF_inflation'])
            adapt=z-targeted[i]
            mix=log(2)-np.logaddexp(-original,-adapt)
            gap=min(float(row['weakest_logBF']),adapt,z-st[i],mix)
            writer.writerow([i,adapt,z-st[i],mix,gap,int(gap>log(100))])
            if gap>log(100):
                passed.append(i)
    print(key,'targeted shapes',len(params),'remaining points',passed)
if __name__=='__main__':
    main(sys.argv[1] if len(sys.argv)>1 else 'base')
