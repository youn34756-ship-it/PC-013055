"""Local tests. Cross-checks against dense covariance and one-dimensional quadrature."""
from lisa import (np, csv, log, sqrt, pi, logsumexp, detector, metrics, experiments,
                  scale_bf, location, SCALES, BREAK, REGIMES, Path, collision)
from stress import harmonics
from scipy.integrate import quad
from response import sky

def direct_scale(g,d):
    # Integration after completing the square with no normal CDF formula.
    terms=[]
    for s in SCALES:
        h=g+s**(-2)
        center=d/h
        floor=max(0.,center)
        def integrand(t):
            return np.exp(-t*t/2+t*(d-floor*h)/sqrt(h))
        integral=quad(integrand,-min(floor*sqrt(h),14.),14.,epsabs=1.e-14)[0]
        terms.append(d*floor-.5*h*floor**2+log(integral*sqrt(2/pi/h)/s))
    return logsumexp(terms)-log(len(terms))

def unit():
    y=np.array([.001,.01,.1,1.,2.,6.,2*pi,4*pi,8*pi,26.2])
    a,e,t=sky(y,32)
    err=np.max(abs(np.array([a,e,t])/sky(y,52)-1))
    assert err<1e-8 and np.max(abs(a/e-1))<1e-11 and np.all(t>0)
    assert abs(a[0]/(4*y[0]**2)-.45)<1e-6
    print('Sky quadrature 32 vs 52, maximum relative difference',err)
    for g in [.01,1.,1e4]:
        for z in [-20,-1,0,1,50,400]:
            d=z*sqrt(g)
            assert abs(float(scale_bf(np.array([g]),np.array([d]))[0])-direct_scale(g,d))<1e-8
    print('18 amplitude integrals validated by direct quadrature.')
    f,n,u,w=detector(80,4.)
    truth,t,bank=experiments(f)
    d,m,v,rho=metrics(t,n,u,w)
    for i in [0,98,150,167,211,229]:
        signal=t[i]
        # Construct the full A,E,T covariance. Separate A and E rows.
        ii=[0,0,1]
        counts=w[ii].copy()
        counts[:2]/=2.
        base=((n[ii]+signal)**2/counts).ravel()
        shifts=u[ii].reshape(-1,4)
        white=shifts/np.sqrt(base[:,None])
        q=np.eye(len(base))+white@white.T
        for b in [signal,collision(f/.003)]:
            y=np.tile(b,3)/np.sqrt(base)
            x=np.tile(signal,3)/np.sqrt(base)
            sol=np.linalg.solve(q,y)
            assert np.isclose(y@sol,(b*b)@d[i]-np.sum((m[i]@b)**2),rtol=1e-8)
            assert np.isclose(x@sol,v[i]@b,rtol=1e-7,atol=1e-8)
    print('Full A,E,T covariance agrees with the four-direction reduction.')
    assert np.max(abs(bank['inflation'][0](f/.002)-collision(f/.002)))==0
    for s in [1/3,-2/3]:
        for k in [70,1000,100000]:
            ref=np.sum(np.arange(1.,k+1)**(-s))
            assert abs(harmonics(np.array([float(k)]),s)[0]/ref-1)<1.e-11
    print('Shared waveform and six harmonic sum tests passed.')
    x=np.linspace(-1,1,1025)
    for width in [.1,.005,.0002]:
        test=-.5*((x-.201)/width)**2
        direct=log(sqrt(2*pi)*width/2)
        ref=location(test[None,:],64,gauss=True)[0]
        medium=location(test[None,:],64)[0]
        print('Gaussian width, Gauss and midpoint log errors',width,ref-direct,medium-direct)
        assert abs(ref-direct)<1e-10
        assert abs(medium-ref)<1e-4
    print('Frequency integral passed narrow synthetic peak controls.')

def load(name):
    return list(csv.DictReader((Path('tables')/(name+'.csv')).open()))

def region():
    main=load('fine')
    assert len(main)==240
    counts=lambda d: (sum(float(r['logBF_null'])>log(100) for r in d),sum(int(r['decisive']) for r in d))
    sets=[]
    for k in REGIMES:
        a=load(k)
        assert len(a)==240
        print(k,'detected, identified',counts(a))
        points=set()
        for i,r in enumerate(a):
            BF=float(r['weakest_logBF'])
            assert abs(BF-min(float(r['logBF_'+s]) for s in ('null','inflation','walls','bumps','plateau')))<1.e-7
            assert float(r['logZcollision_rel0'])-float(r['logBF_null'])+float(r['logBF_inflation'])<=log(17)+1e-5
            if int(r['decisive']):
                points.add(i)
        sets.append(points)
    print('All five reference variants, intersection',len(set.intersection(*sets)))
    for typ in ['','stress_']:
        a,b=load(typ+'base'),load(typ+'fine')
        key='weakest_logBF' if not typ else 'conservative_gap'
        gaps=np.array([[float(r[key]) for r in data] for data in [a,b]])
        unstable=np.flatnonzero((gaps[0]>log(100))!=(gaps[1]>log(100)))
        print(typ+'max log BF change',np.max(abs(gaps[1]-gaps[0])),'classification changes',unstable.tolist())
        print(typ+'nearest fine margin',min(abs(gaps[1]-log(100))))
    stress=load('stress_fine')
    with (Path('tables')/'region.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('point mechanism alpha beta_H T_GeV v min_logBF stress_min_logBF all_reference_variants stress_pass'.split())
        for i,(r,s) in enumerate(zip(main,stress)):
            if int(r['decisive']):
                w.writerow([i,r['source'],r['alpha'],r['beta_H'],r['T_GeV'],r['v'],
                            r['weakest_logBF'],s['conservative_gap'],int(i in set.intersection(*sets)),s['decisive']])
    print('Additional competitors, surviving fine IDs',[i for i,r in enumerate(stress) if int(r['decisive'])])
    winners=[]
    for key in REGIMES:
        table=load('stress_'+key)
        assert len(table)==240
        ids={j for j,r in enumerate(table) if int(r['decisive'])}
        assert all(int(r['point'])==j for j,r in enumerate(table))
        winners.append(ids)
        print('Expanded',key,len(ids))
    print('Expanded intersection',sorted(set.intersection(*winners)))
if __name__=='__main__':
    unit()
    region()
