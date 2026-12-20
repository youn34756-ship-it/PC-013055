"""Equal-arm first-generation TDI. Integrate the two tensor polarizations over a uniform sky."""
import numpy as np

def sky(y,n=32):
    z,w=np.polynomial.legendre.leggauss(n)
    z=np.repeat(z,2*n)
    weight=np.repeat(w/(4*n),2*n)
    phi=np.tile(np.arange(2*n)*np.pi/n,n)
    k=np.array([np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z])
    m=np.array([-np.sin(phi),np.cos(phi),np.zeros_like(phi)])
    l=np.cross(k.T,m.T).T
    pos=np.array([[0.,0.,0.],[1.,0.,0.],[.5,np.sqrt(.75),0.]])
    edges=np.roll(pos,-1,axis=0)-pos
    mid=pos+edges/2
    mu=edges@k
    loc=mid@k
    a,b=edges@m,edges@l
    pol=np.stack((a*a-b*b,2*a*b),axis=-1)
    cut=[]
    for start in range(0,len(y),24):
        x=y[start:start+24,None,None]
        delay=np.exp(-1j*x)
        phase=np.exp(-1j*x*loc)
        fwd=phase*np.sinc(x*(1-mu)/(2*np.pi))
        rev=phase*np.sinc(x*(1+mu)/(2*np.pi))
        # Common phase and factor -ix/2 omitted. X_i is previous arm minus next.
        f1=(fwd+delay*rev)[...,None]*pol
        f2=(rev+delay*fwd)[...,None]*pol
        xyz=np.roll(f1,1,axis=1)-f2
        A=(xyz[:,2]-xyz[:,0])/np.sqrt(2)
        E=(xyz[:,0]-2*xyz[:,1]+xyz[:,2])/np.sqrt(6)
        # Divide out the additional T null analytically before squaring.
        T=np.sum((fwd-rev)[...,None]*pol,axis=1)/np.sqrt(3)
        def avg(g):
            return np.sum(abs(g)**2,axis=2)@weight*x[:,0,0]**2/4
        cut.append(np.array([avg(A),avg(E),avg(T)]))
    return np.hstack(cut)
