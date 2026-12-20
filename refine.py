"""High-order verification for all reference and near-threshold positive claims."""
from lisa import (np,csv,log,logsumexp,Path,REGIMES,detector,experiments,metrics,
                  scale_bf,BREAK,location,bpl)
from check import load,unit
from stress import strings

def refine():
    key='fine'
    n,nx,sub,years,geo,width=REGIMES[key]
    f,N,U,W=detector(n,years,geo,width)
    truth,T,bank=experiments(f)
    table=load(key)
    ids=np.array([i for i,r in enumerate(table) if float(r['weakest_logBF'])>log(100)-3])
    D,M,V,rho=metrics(T[ids],N,U,W)
    bank['design']=[lambda x,a=a:bpl(x,*map(float,(a['left'],a['right'],a['delta']))) for a in load('design')]
    freq=np.logspace(*BREAK,nx+1)
    X=f[None,:]/freq[:,None]
    def profile(S):
        proj=(M.reshape(-1,n)@S).reshape(len(ids),4,-1)
        g=D@(S*S)-np.sum(proj**2,axis=1)
        return scale_bf(g,V@S)
    results={}
    for label,funs in bank.items():
        scores=[location(profile(fun(X).T.copy()),sub,gauss=True) for fun in funs]
        results[label]=logsumexp(scores,axis=0)-log(len(scores))
    pt=np.logaddexp(results['fluid'],results['collision'])-log(2)
    best=np.maximum.reduce([np.zeros(len(ids))]+[results[s] for s in ('inflation','walls','bumps','plateau')])
    st=np.stack([strings(f,m,u) for m in (1e-11,1e-10,1e-9) for u in (.3,.9)],axis=1)
    ext=np.maximum.reduce([best,results['design'],logsumexp(profile(st),axis=1)-log(6)])
    old=load('stress_fine')
    err1=pt-best-np.array([float(table[i]['weakest_logBF']) for i in ids])
    err2=pt-ext-np.array([float(old[i]['conservative_gap']) for i in ids])
    print('Gauss re-integration for',len(ids),'points, max reference and expanded log errors',
          abs(err1).max(),abs(err2).max())
    print('surviving point IDs',ids[pt-ext>log(100)].tolist())
    assert all((pt-best>log(100))==[bool(int(table[i]['decisive'])) for i in ids])
    assert all((pt-ext>log(100))==[bool(int(old[i]['decisive'])) for i in ids])
    with (Path('tables')/'quadrature.csv').open('w',newline='') as file:
        out=csv.writer(file,lineterminator='\n')
        out.writerow(['point','gauss_reference','gauss_expanded','difference_reference','difference_expanded'])
        out.writerows(zip(ids,pt-best,pt-ext,err1,err2))
if __name__=='__main__':
    unit()
    refine()
