"""PC-13055. Gaussian local band-power forecast with proper shape and scale priors."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import csv
from itertools import product
from pathlib import Path
from math import log, pi, sqrt
import argparse
import numpy as np
from scipy.special import log_ndtr, logsumexp
from scipy.interpolate import CubicSpline
from response import sky

C=299792458.
YEAR=31557600.
H100=1.e5/3.085677581491367e22
GSTAR=106.75
CS=1/sqrt(3)
RED=1.64e-5*(100/GSTAR)**(1/3)
ALPHAS=(.04,.10,.20,.30)
BETAS=(20.,60.,180.,540.)
SPEEDS=(.88,.94,.99)
TEMPS=(20.,100.,500.,2500.)
SCALES=10.**np.arange(-5,7) # in 10^-12 h^2 Omega
BREAK=(-6.,0.)
REGIMES={'base':(360,512,32,4.,False,1.),
         'fine':(720,1024,64,4.,False,1.),
         'three_year':(360,512,32,3.,False,1.),
         'geometry':(360,512,32,4.,True,1.),
         'wide':(360,512,32,4.,False,2.)}

def detector(n,years,geometry=False,width=1.):
    # Log cells integrate Fourier mode counts using their exact widths.
    edges=np.geomspace(1.e-5,.5,n+1)
    f=np.sqrt(edges[1:]*edges[:-1])
    df=np.diff(edges)
    y=2*pi*f*2.5e9/C
    c=np.cos(y)
    if geometry:
        # Paper A.1-A.5 with geometry factors on both noise and response.
        ra=4*y*y
        rt=2*y*y/(1-c)
    else:
        ai,ei,rt=sky(y,32 if n<700 else 40)
        ra=(ai+ei)/2
    tm=(3.e-15/(2*pi*f*C))**2*(1+(.0004/f)**2)*(1+(f/.008)**4)
    op=(15.e-12*2*pi*f/C)**2*(1+(.002/f)**4)
    conv=4*pi**2*f**3/(3*H100**2)*1.e12
    acc=conv*tm*np.array([8*(1+c+c*c)/ra,4*(1-c)/rt])
    met=conv*op*np.array([2*(2+c)/ra,2/rt])
    knee=10**(-2.49)*years**(-.37)
    f1=10**(-2.72)*years**(-.15)
    gal=1.e12*10**(-7.84)*.5*f**(2/3)*(1+np.tanh((knee-f)/.00067))*np.exp(-(f/f1)**1.56)
    ext=1.e12*10**(-12.38)*(f/.001)**(2/3)
    total=acc+met+gal+ext
    # Additive Gaussian calibration errors in linear power (local forecast).
    U=width*np.stack([.4*acc,.4*met,np.broadcast_to(.21*log(10)*gal,total.shape),
                       np.broadcast_to(.17*log(10)*ext,total.shape)],axis=-1)
    modes=years*YEAR*df*np.array([[2.],[1.]])
    return f,total,U,modes

def hydrodynamics(alpha,v):
    j=(sqrt(2*alpha/3+alpha**2)+CS)/(1+alpha)
    assert 1>=v>=j
    kc=sqrt(alpha)/(.135+sqrt(.98+alpha))
    kd=alpha/(.73+.083*sqrt(alpha)+alpha)
    kappa=(j-1)**3*(j/v)**2.5*kc*kd/(((j-1)**3-(v-1)**3)*j**2.5*kc+(v-1)**3*kd)
    return .6*kappa*alpha/(1+alpha)

def hubble(T):
    return 1.65e-5*(GSTAR/100)**(1/6)*(T/100)

def bpl(x,a,b,d):
    # asymptotic indices a and b. d is the inverse sharpness.
    return x**a*((1+x**(1/d))/2)**((b-a)*d)

def wall(x,b,c):
    return ((3+b)/(b*x**(-3/c)+3*x**(b/c)))**c

def dbpl(x,r,n,a,b):
    # x=f/f2, r=f2/f1, slopes (3,1,n). Normalize at f2.
    return x**3*((1+(x*r)**a)/(1+r**a))**(-2/a)*((1+x**b)/2)**((n-1)/b)

def fluid(alpha,beta,v):
    k=hydrodynamics(alpha,v)
    R=(8*pi)**(1/3)*v/beta
    delta=(v-CS)/v
    tau=min(R/sqrt(.75*k),1.)
    r=2.5/delta
    os=.1*k
    sa=1.e12*RED*.11*k**2*tau*R*(sqrt(2)+2*r/(1+r*r))/pi
    ma=1.e12*RED*4.37e-3*os**2*R**2
    fm=2.2/R
    fs=.5/(delta*R)
    rm=2.2*2/sqrt(.75*os)
    def spectrum(x):
        return sa*dbpl(x,r,-3,2,4)+ma*dbpl(x*fs/fm,rm,-8/3,4,2.15)
    amp=spectrum(1.)
    return lambda x:spectrum(x)/amp,fs,amp

def collision(x):
    return bpl(x,2.4,-2.4,1/1.2)

def experiments(f):
    bank={'fluid':[],'collision':[collision]}
    truth=[]
    for alpha,beta,v in product(ALPHAS,BETAS,SPEEDS):
        fun,rel,amp=fluid(alpha,beta,v)
        bank['fluid'].append(fun)
        for T in TEMPS:
            fb=rel*hubble(T)
            truth.append(('fluid',alpha,beta,T,v,fb,amp,fun))
    for alpha,beta,T in product((1.,3.,10.),BETAS,TEMPS):
        amp=RED*1.e12*.05*(alpha/(1+alpha))**2/beta**2
        truth.append(('collision',alpha,beta,T,1.,.11*hubble(T)*beta,amp,collision))
    bank['walls']=[lambda x,b=b,c=c:wall(x,b,c) for b,c in product((.5,.75,1.),(.3,1.65,3.))]
    # Include exact collision duplicate and limiting shapes of the acoustic spectrum.
    specs=[(2.4,-2.4,1/1.2),(4,0,1.),(2.65,-2.1,5.3),(1,-3,.25),(3,1,.5)]
    specs+=list(product((1.,2.,3.),(-1.,-3.),(.25,1.)))
    bank['inflation']=[lambda x,a=a,b=b,d=d:bpl(x,a,b,d) for a,b,d in specs]
    bank['bumps']=[lambda x,s=s:np.exp(-.5*(np.log(x)/s)**2) for s in (.2,.5,1.)]
    bank['plateau']=[lambda x:np.ones_like(x)]
    signal=np.array([amp*fun(f/fb) for _,_,_,_,_,fb,amp,fun in truth])
    return truth,signal,bank

def metrics(true,noise,U,modes):
    # Eliminate the four common linear nuisance directions by a rank-four downdate.
    W=modes/(noise+true[:,None,:])**2
    G=np.einsum('ncf,cfi,cfj->nij',W,U,U,optimize=True)+np.eye(4)
    L=np.linalg.cholesky(G)
    T=np.einsum('ncf,cfi->nif',W,U,optimize=True)
    M=np.linalg.solve(L,T)
    D=W.sum(1)
    MT=np.einsum('nif,nf->ni',M,true)
    V=D*true-np.einsum('nif,ni->nf',M,MT)
    return D,M,V,np.sum(true*V,axis=1)

def scale_bf(g,d):
    # shape norm and data overlap in the marginalized metric
    assert np.min(g)>0
    ans=np.full_like(d,-np.inf)
    for tau in SCALES:
        norm=g+tau**(-2)
        z=d/np.sqrt(norm)
        a=log(2)-.5*np.log1p(g*tau*tau)+.5*z*z+log_ndtr(z)
        ans=np.logaddexp(ans,a)
    return ans-log(len(SCALES))

def location(logbf,sub,gauss=False):
    # Integrate a cubic interpolant of log evidence, keeping peaks in log space.
    # Only refine cells whose cubic can approach the best sampled value.
    n=logbf.shape[1]-1
    x=np.arange(n+1)
    co=CubicSpline(x,logbf,axis=1).c.transpose(0,2,1)
    edges=np.maximum(logbf[:,1:],logbf[:,:-1])
    # For a cubic, distance above the larger endpoint is <= sup |f''| / 8.
    curvature=np.maximum(abs(2*co[1]),abs(6*co[0]+2*co[1]))
    peak=logbf.max(1)
    i,j=np.where(edges+curvature/8>=peak[:,None]-44)
    # Few substeps suffice where all cubic coefficients are small.
    integrals=np.full(len(i),-np.inf)
    high=(abs(co[0,i,j])+abs(co[1,i,j])+abs(co[2,i,j]))>1.
    for select,num in ((~high,8 if gauss else 4),(high,sub)):
        active=np.flatnonzero(select)
        if gauss:
            node,weight=np.polynomial.legendre.leggauss(num)
            u=(node+1)/2
        else:
            u=(np.arange(num)+.5)/num
        for start in range(0,len(active),8192):
            idx=active[start:start+8192]
            a,b,c,d=co[:,i[idx],j[idx],None]
            val=((a*u+b)*u+c)*u+d
            mx=val.max(1)
            v=np.exp(val-mx[:,None])
            integrals[idx]=mx+np.log(v@(weight/2) if gauss else np.mean(v,axis=1))
    # Stable, grouped log sums.
    first=np.r_[0,np.flatnonzero(np.diff(i))+1]
    mx=np.maximum.reduceat(integrals,first)
    return mx+np.log(np.add.reduceat(np.exp(integrals-mx[i]),first))-log(n)

def evaluate(key):
    n,nx,sub,years,geo,width=REGIMES[key]
    f,N,U,W=detector(n,years,geo,width)
    truth,true,bank=experiments(f)
    D,M,V,rho2=metrics(true,N,U,W)
    freq=np.logspace(*BREAK,nx+1)
    x=f[None,:]/freq[:,None]
    # Matrix products evaluate all injected signals for each candidate shape.
    A=np.vstack((V,M.reshape(-1,n)))
    results={}
    for model,funcs in bank.items():
        vals=[]
        for fun in funcs:
            S=fun(x).T.copy()
            proj=A@S
            d=proj[:len(truth)]
            m=proj[len(truth):].reshape(len(truth),4,-1)
            g=D@(S*S)-np.einsum('ijk,ijk->ik',m,m)
            log_at=scale_bf(g,d)
            vals.append(location(log_at,sub))
        results[model]=logsumexp(vals,axis=0)-log(len(vals))
        print(key,model,len(funcs),'complete',flush=True)
    # Equal prior mass on the two PT mechanisms.
    pt=np.logaddexp(results['fluid'],results['collision'])-log(2)
    other=['walls','inflation','bumps','plateau']
    mat=np.vstack([np.zeros_like(pt)]+[results[s] for s in other])
    gap=pt-mat.max(0)
    assert np.all(results['collision']-results['inflation']<=log(17)+1.e-5)
    Path('tables').mkdir(exist_ok=True)
    with open('tables/'+key+'.csv','w',newline='') as fh:
        out=csv.writer(fh,lineterminator='\n')
        out.writerow('source alpha beta_H T_GeV v break_Hz h2Omega_at_break norm logBF_null logBF_walls logBF_inflation logBF_bumps logBF_plateau weakest_logBF closest decisive logZfluid_rel0 logZcollision_rel0 mimic_fraction_limit'.split())
        for i,row in enumerate(truth):
            closest=(['null']+other)[int(np.argmax(mat[:,i]))]
            limit=(.01-np.exp(-gap[i]))/(-np.expm1(-gap[i])) if gap[i]>log(100) else 0.
            out.writerow([*row[:6],row[6]*1e-12,sqrt(rho2[i]),*(pt[i]-mat[:,i]),gap[i],closest,
                          int(gap[i]>log(100)),results['fluid'][i],results['collision'][i],limit])
    for s in ['fluid','collision']:
        ix=np.array([row[0]==s for row in truth])
        print(key,s,'N',ix.sum(),'detect',sum(pt[ix]>log(100)),'identify',sum(gap[ix]>log(100)),
              'gap range',min(gap[ix]),max(gap[ix]),flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('regime',nargs='?',default='base',choices=list(REGIMES))
    evaluate(parser.parse_args().regime)
