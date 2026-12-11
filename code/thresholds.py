# Thomas-Fermi atom: Sommerfeld tail constant, kappa(0), zero-energy thresholds, T_s
import numpy as np, warnings; warnings.filterwarnings('ignore')
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sig=(np.sqrt(73)-7)/2; K=12
def coeffs(c1):
    # chi = 144 x^-3 sum_k A_k t^k, t = x^-sigma ; A_k[(3+k sigma)(4+k sigma)-18] = 12 [t^k] w^(3/2)
    A=np.zeros(K+1); A[0]=1; A[1]=c1
    for k in range(2,K+1):
        a=1.5; w=A.copy(); w[k:]=0; p=np.zeros(k+1); p[0]=1
        for n in range(1,k+1): p[n]=sum((a*j-(n-j))*w[j]*p[n-j] for j in range(1,n+1))/n
        A[k]=12*p[k]/((3+k*sig)*(4+k*sig)-18)
    return A
def chi_as(x,A): t=x**-sig; return 144/x**3*np.polyval(A[::-1],t)
def dchi_as(x,A):
    k=np.arange(K+1); return 144*np.sum(A*(-3-k*sig)*x**(-4.0-k*sig))
XS=200.0
def inward(c1,dense=False):
    A=coeffs(c1); y0=[chi_as(XS,A),dchi_as(XS,A)]
    f=lambda x,y: [y[1], np.sign(y[0])*abs(y[0])**1.5/np.sqrt(x)]
    return solve_ivp(f,[XS,1e-9],y0,method='DOP853',rtol=1e-13,atol=1e-22,dense_output=dense)
g=lambda c: inward(c).y[0,-1]-1
c1=brentq(g,-14,-12.5,xtol=1e-13); s=inward(c1,True); print('c1=%.8f chi(0)-1=%.1e slope(0)=%.10f'%(c1,s.y[0,-1]-1,s.y[1,-1]))
from scipy.integrate import quad
AC=coeffs(c1); S=s.sol
def chi(x): return S(x)[0] if x<XS else chi_as(x,AC)
b0=0.5*(3*np.pi/4)**(2/3)
I1=sum(quad(lambda x: np.sqrt(chi(x)/x),a,b,limit=500,epsabs=1e-14)[0] for a,b in ((0,1),(1,10),(10,XS)))+quad(lambda x: np.sqrt(chi_as(x,AC)/x),XS,np.inf,epsabs=1e-15)[0]
k0=np.sqrt(2*b0)*I1/np.pi; print('kappa(0)=%.9f'%k0)
X=6000.0
def run(A,l,events=False):
    xs=1e-6; f=lambda x,y: [y[1],(l*(l+1)/x**2-A*chi(x)/x)*y[0]]
    u0=1-A*xs/(2*(l+1)); du0=(l+1)/xs*(1-A*xs*(l+2)/(2*(l+1)**2))
    return solve_ivp(f,[xs,X],[u0,du0],method='DOP853',rtol=1e-11,atol=1e-30,events=(lambda x,y:y[0]) if events else None)
def grow(A,l): s=run(A,l); u,du=s.y[:,-1]; return (l*u+X*du)/((2*l+1)*X**(l+1))
def thresh(n,l):
    nr=n-l-1; Ag=2*b0*((n+l/2+.25)/k0)**2
    lo,hi=Ag*0.6,Ag*1.6
    while hi-lo>1e-4*Ag:
        mid=(lo+hi)/2
        if len(run(mid,l,True).t_events[0])>=nr+1: hi=mid
        else: lo=mid
    A=brentq(lambda a: grow(a,l),lo*0.999,hi*1.001,xtol=1e-11); return A,(A/(2*b0))**1.5
res={}
for n,l in ((11,0),(7,5),(5,0),(10,0),(20,0),(30,0)):
    A,Z=thresh(n,l); res[(n,l)]=Z; z=Z**(1/3)
    print('%d l=%d A=%.5f Z=%.3f  k0 z-(n+l/2+1/4)=%+.5f'%(n,l,A,Z,k0*z-(n+l/2+.25)))
from scipy.special import gamma as G
nu=0.5; E=(np.pi/2)*G(-1-sig)*G(nu+1+sig/2)/(2**(-1-sig)*G(-sig/2)**2*G(nu-sig/2))
T=abs(c1)/np.pi*(12*np.sqrt(2*b0))**(-sig)*E; print('E_s=%.6f T_s=%.6f'%(E,T))
for n in (5,10,20,30,11):
    z=res[(n,0)]**(1/3); print(n,'resid*z after T: %.4f'%((k0*z-(n+.25)-T*z**-sig)*z))
# Perreault-style leading estimate and corrected
z0=11.25/k0; print('leading Z(11s)=%.2f'%z0**3)
zz=brentq(lambda z: k0*z-11.25-T*z**-sig+0.0339/z,6,7.5); print('with T and -0.0339/z: Z=%.2f ; with T only %.2f'%(zz**3,brentq(lambda z:k0*z-11.25-T*z**-sig,6,7.5)**3))

# order of first binding for n+l <= 11 and 7h
L='spdfghiklmn'; out=[]
for N in range(1,12):
    for l in range(0,N):
        n=N-l
        if n<=l: continue
        A,Z=thresh(n,l); out.append((Z,n,l,N))
out.sort(); print('count',len(out))
mad=sorted(out,key=lambda t:(t[3],t[1]))
for i,(a,b) in enumerate(zip(out,mad)):
    if a[1:]!=b[1:]: print('first departure at position',i+1, 'computed', '%d%s Z=%.3f'%(a[1],L[a[2]],a[0]), 'madelung expects', '%d%s Z=%.3f'%(b[1],L[b[2]],b[0])); break
for Z,n,l,N in out: 
    if N>=10: print('%d%s %.3f'%(n,L[l],Z))
# p and d: formula T_nu against the computed excess
for l in (1,2):
    nu=l+0.5; E=(np.pi/2)*G(-1-sig)*G(nu+1+sig/2)/(2**(-1-sig)*G(-sig/2)**2*G(nu-sig/2)); T=abs(c1)/np.pi*(12*np.sqrt(2*b0))**(-sig)*E
    for n in (10,20,30):
        A,Z=thresh(n+l,l); z=Z**(1/3); ex=k0*z-(n+l+l/2+.25)
        print('l=%d n_r+1=%d (state %d%s) Z=%.3f excess %+.5f T_nu=%.6f T z^-sig=%.5f (excess-T z^-sig)*z=%+.4f'%(l,n,n+l,'pd'[l-1],Z,ex,T,T*z**-sig,(ex-T*z**-sig)*z))
