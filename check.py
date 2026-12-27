"""Independent arithmetic checks. No tuning and no changed limits."""
from model import *
import cmath
import model
from math import log10

def rk(p,d,i,v,dt=T,sub=8):
    top,u,_,R,L,C,r=p
    def slopes(j,w):
        if top=='Buck': return (u*d-r*j-w)/L,(j-w/R)/C
        return (u-r*j-(1-d)*w)/L,((1-d)*j-w/R)/C
    h=dt/sub
    for _ in range(sub):
        a,b=slopes(i,v)
        c,e=slopes(i+a*h/2,v+b*h/2)
        f,g=slopes(i+c*h/2,v+e*h/2)
        j,k=slopes(i+f*h,v+g*h)
        i+=h*(a+2*c+2*f+j)/6
        v+=h*(b+2*e+2*g+k)/6
    return i,v

def switched(p,d,i,v,n=8):
    for s,h in [(0,(1-d)/2),(1,d),(0,(1-d)/2)]:
        i,v=rk(p,s,i,v,T*h,n)
    return i,v

def gaincheck(p,g,pwm_state=None):
    # Numerical Jacobian using differential-equation integration, direct phasor solve.
    d,i=eq(p)
    v=p[2]
    step=rk
    if pwm_state:
        d,i,v=pwm_state
        step=switched
    def col(x,y,z):
        h=1e-5
        plus=step(p,d+z*h,i+x*h,v+y*h)
        minus=step(p,d-z*h,i-x*h,v-y*h)
        return [(a-b)/(2*h) for a,b in zip(plus,minus)]
    (a,c),(b,e),(x,y)=col(1,0,0),col(0,1,0),col(0,0,1)
    kp,ki,kd=g
    if pwm_state:
        alpha=model.ALPHA
        f=kd*(1-alpha)/T
        num=mul([y,c*x-a*y],[kp+f,-kp*(1+alpha)+ki*T-2*f,kp*alpha-ki*T*alpha+f])
        den=mul([1.,-a-e,a*e-b*c],[1.,-1-alpha,alpha])+[0.]
        assert stable(num,den), 'Unstable local PWM state'
    def H(f):
        z=cmath.exp(2j*pi*T*f)
        ctrl=kp+ki*T/(z-1)+kd*(1-model.ALPHA)*(z-1)/(z-model.ALPHA)/T
        return (c*x+(z-a)*y)/((z-a)*(z-e)-b*c)*ctrl/z
    pc,gc=[],[]
    prev=.001
    hp=H(prev)
    for f in [*range(5,50000,5),49999.9999]:
        h=H(f)
        for kind in (0,1):
            fun=(lambda r:abs(r)-1) if not kind else (lambda r:r.imag)
            if fun(hp)*fun(h)<0:
                lo,hi=prev,f
                for _ in range(35):
                    mid=(lo+hi)/2
                    if fun(H(mid))*fun(hp)>0:lo=mid
                    else:hi=mid
                val=H(mid)
                if not kind: pc.append((mid,180+cmath.phase(val)*180/pi if val.imag<=0 else cmath.phase(val)*180/pi-180))
                elif val.real<0:gc.append((mid,-20*log10(abs(val))))
        prev,hp=f,h
    if H(50000).real<0:gc.append((50000.,-20*log10(abs(H(50000)))))
    if pwm_state: return min(a for _,a in pc),min(a for _,a in gc)
    ref=margins(p,g)
    diffs=[]
    for a1,a2 in [(pc,ref['unity']),(gc,ref['neg'])]:
        assert len(a1)==len(a2),(p,g,a1,a2)
        diffs.extend((abs(h-j),abs(k-l)) for (h,k),(j,l) in zip(a1,a2))
    return max(e[0] for e in diffs),max(e[1] for e in diffs),pc,gc
