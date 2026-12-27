"""82. SI units, continuous conduction only. Python stdlib, AI local work."""
from math import sqrt, exp, sin, cos, sinh, cosh, pi, atan2, log10
from itertools import product

T = 1e-5
ALPHA = .65
LOW, HIGH = .05, .85
NOM = {'Buck':(12.,5.,5.), 'Boost':(5.,9.,12.)} # input, target, R
VAR = {'N':(1.,1.,1.), 'A':(.85,1.2,1.25), 'B':(1.15,.8,.75)}
TRAIN = [('up',1.05,1.),('down',.95,1.),('heavy',1.,.8),('light',1.,1.25)]
TEST = [('up',1.09,1.),('down',.91,1.),('heavy',1.,.7),('light',1.,1.4)]

def params(top,corner='N',line=1.,load=1.):
    u,v,R=NOM[top]
    l,c,r=VAR[corner]
    return top,u*line,v,R*load,1e-4*l,2.2e-4*c,.12*r

def eq(p):
    top,u,v,R,L,C,r=p
    if top=='Buck':
        return (v+r*v/R)/u,v/R
    q=(u+sqrt(u*u-4*r*v*v/R))/(2*v)
    return 1-q,v/(R*q)

def ff(top,u):
    _,v,R=NOM[top]
    try:
        return eq(params(top,line=u/NOM[top][0]))
    except ValueError: # no real steady state, request high rail; no current prediction
        return 1.,None

def kernel(p,d,t):
    # dx = A x + (s,0); exact interval map M x + h, M=exp(A t)
    top,u,v,R,L,C,r=p
    q,s=(1.,d*u/L) if top=='Buck' else (1-d,u/L)
    a,b,c,e=-r/L,-q/L,q/C,-1/(R*C)
    m=(a+e)/2
    w2=((a-e)/2)**2+b*c
    w=sqrt(abs(w2))
    j,k=(cos(w*t),sin(w*t)) if w2<0 else (cosh(w*t),sinh(w*t))
    h=exp(m*t)
    f=h*k/w if w else h*t
    A,B,D,E=h*j+f*(a-m),f*b,f*c,h*j+f*(e-m)
    x,y=-e*s/(a*e-b*c),c*s/(a*e-b*c)
    return A,B,D,E,(1-A)*x-B*y,(1-E)*y-D*x

def apply(M,i,v):
    a,b,c,e,x,y=M
    return a*i+b*v+x,c*i+e*v+y

def pwm(p,d,i,v):
    # off/on/off, centred switch. Return all switching edges.
    off=kernel(p,0.,T*(1-d)/2)
    j,w=apply(off,i,v)
    k,x=apply(kernel(p,1.,T*d),j,w)
    h,y=apply(off,k,x)
    return h,y,min(i,j,k,h),max(i,j,k,h),max(v,w,x,y)-min(v,w,x,y)

def periodic(p,d):
    i,v=pwm(p,d,0.,0.)[:2]
    a,c=pwm(p,d,1.,0.)[:2]
    b,e=pwm(p,d,0.,1.)[:2]
    a,b,c,e=1-a+i,i-b,v-c,1-e+v
    return (e*i-b*v)/(a*e-b*c),(a*v-c*i)/(a*e-b*c)

def plant(p):
    top,u,v,R,L,C,r=p
    d,i=eq(p)
    a,b,c,e,_,_=kernel(p,d,T)
    # implicit derivative of equilibrium x*(d); Bd=(I-Ad) dx*/dd
    if top=='Buck':
        dv=u/(1+r/R)
        di=dv/R
    else:
        q=1-d
        dv=v*(q*q-r/R)/(q*(q*q+r/R))
        di=2*i*q/(q*q+r/R)
    x,y=(1-a)*di-b*dv,(1-e)*dv-c*di
    return (y,c*x-a*y),(1.,-a-e,a*e-b*c),dv

def mul(x,y):
    ans=[0.]*(len(x)+len(y)-1)
    for j,a in enumerate(x):
        for k,b in enumerate(y):
            ans[j+k]+=a*b
    return ans

def loop(p,g,delay=1):
    kp,ki,kd=g
    n,d,_=plant(p)
    f=kd*(1-ALPHA)/T
    nc=(kp+f,-kp*(1+ALPHA)+ki*T-2*f,kp*ALPHA-ki*T*ALPHA+f)
    return mul(n,nc),mul(d,[1.,-1-ALPHA,ALPHA])+[0.]*delay

def poly(c,z):
    y=0.
    for a in c:
        y=y*z+a
    return y

def stable(n,d):
    # Schur recursion, real coefficients in descending order
    h=[a+b for a,b in zip(d,[0.]*(len(d)-len(n))+n)]
    while len(h)>1:
        if abs(h[0])<=abs(h[-1]):
            return False
        r=h[-1]/h[0]
        h=[a-r*b for a,b in zip(h,h[::-1])][:-1]
    return True

def roots(c,func=None):
    # Derivative zeros partition [-1,1] into monotone intervals.
    while c and c[0]==0:
        c=c[1:]
    if len(c)<2:
        return []
    f=func or (lambda x:poly(c,x))
    bounds=[-1.]+roots([a*(len(c)-1-j) for j,a in enumerate(c[:-1])])+[1.]
    ans=[]
    for a,b in zip(bounds,bounds[1:]):
        fa,fb=f(a),f(b)
        if fa==0: ans.append(a)
        if (fa<0<fb) or (fb<0<fa):
            for _ in range(55):
                m=(a+b)/2
                if m==a or m==b: break
                if (f(m)>0)==(fa>0): a=m
                else: b=m
            ans.append((a+b)/2)
    return ans

def margins(p,g):
    from math import acos
    n,d=loop(p,g)
    K=len(d)-1
    # real autocorrelation difference via Chebyshev T_k; quadrature via U_(k-1)
    gain=[0.]*(K+1)
    imag=[0.]*(K+1)
    for u,sgn in ((n,1),(d,-1)):
        for i,x in enumerate(u[::-1]):
            for j,y in enumerate(u[::-1]):
                gain[abs(i-j)]+=sgn*x*y
    for i,x in enumerate(n[::-1]):
        for j,y in enumerate(d[::-1]):
            imag[abs(i-j)]+=x*y*((i>j)-(i<j))
    def cheb(coeff,U):
        a,b=[0.]*K,[1.]+[0.]*K
        val=[0.]*(K+1)
        for j,r in enumerate(coeff):
            val=[x+r*y for x,y in zip(val,b)]
            a,b=b,[x*(1 if j==0 and not U else 2)-y for x,y in zip([0.]+b,a+[0.])]
        return val[::-1]
    def nd(x):
        z=complex(x,sqrt(max(0.,1-x*x)))
        return poly(n,z),poly(d,z)
    def diff(x):
        a,b=nd(x)
        return abs(a)**2-abs(b)**2
    def quadr(x):
        if abs(x)==1: return poly(ci,x)
        a,b=nd(x)
        return (a*b.conjugate()).imag/sqrt(1-x*x)
    cg=cheb(gain,False)
    ci=cheb(imag[1:],True)
    pc,gc=[],[]
    for x in roots(cg,diff):
        a,b=nd(x)
        z=a/b
        pc.append((acos(x)/(2*pi*T),180+atan2(z.imag,z.real)*180/pi if z.imag<=0 else atan2(z.imag,z.real)*180/pi-180))
    for x in [-1.]+roots(ci,quadr):
        a,b=nd(x)
        if (a*b.conjugate()).real<0:
            gc.append((acos(x)/(2*pi*T),20*log10(abs(b/a))))
    return dict(stable=stable(n,d),pm=min((v for _,v in pc),default=-999.),
                gm=min((v for _,v in gc),default=float('inf')),unity=sorted(pc),neg=sorted(gc))

def good(m):
    return m['stable'] and m['pm']>=45 and m['gm']>=6

def trial(top,corner,line,load,g,pulse=False,sw=False,count=4000,delay=1,
          noise=0.,restore=None,trace=None,extra=None,record=None):
    from collections import deque
    p0=params(top,corner)
    p1=params(top,corner,line,load)
    d,i=eq(p0)
    _,u0,ref,*_=p0
    v=ref
    if sw:
        i,v=periodic(p0,d)
    kp,ki,kd=g
    old,prev_i=ff(top,u0)
    integ=d-old
    der=err=0.
    queue=deque([d]*delay)
    peak=-1e9
    trough=1e9
    imin=1e9
    imax=-1e9
    edge=iae=tail=tv=jump=0.
    sat=settle=0
    first=None
    last=d
    start=-4000 if sw else 0
    for k in range(start,count):
        p=p0 if k<0 or (restore is not None and k>=restore) else p1
        u=p[1]*(1+(noise if k%2==0 else -noise)) if k>=0 else u0
        base,inew=ff(top,u)
        comp=0.
        if pulse and inew is not None and prev_i is not None and u!=u0:
            a,b=(u,old) if top=='Buck' else (ref,1.)
            comp=(1e-4*(inew-prev_i)/T-b*(u-u0))/a
        en=ref-v
        if extra is not None:
            comp,bias=extra(u-u0,inew,prev_i,en,err)
            integ+=bias
        old,prev_i,u0=base,inew,u
        der=ALPHA*der+(1-ALPHA)*(en-err)/T
        err=en
        raw=base+comp+kp*err+integ+kd*der
        cmd=max(LOW,min(HIGH,raw))
        if (raw-cmd)*err<=0:
            integ+=ki*T*err
        queue.append(cmd)
        d=queue.popleft()
        if record is not None:record.append((k,cmd,d))
        if sw:
            i,v,lo,hi,span=pwm(p,d,i,v)
        else:
            prior=i
            i,v=apply(kernel(p,d,T),i,v)
            lo,hi,span=min(prior,i),max(prior,i),0.
        if lo<=0 and first is None: first=k
        if k<0:
            last=cmd  # keep cmd[-1] even when the applied duty is delayed
            continue
        dv=v-ref
        if trace is not None:
            trace(k+1,p[1],p[3],d,cmd,i,v,lo,hi,span,raw)
        peak=max(peak,dv)
        trough=min(trough,dv)
        imin=min(imin,lo)
        imax=max(imax,hi)
        edge=max(edge,span)
        iae+=abs(dv)*T*1000
        if abs(dv)>.01*ref: settle=k+1
        if k>=count-100: tail=max(tail,abs(dv))
        sat+=int(raw!=cmd)
        jump=max(jump,abs(cmd-last))
        tv+=abs(cmd-last)
        last=cmd
    return dict(iae=iae,peak=max(peak,-trough),over=max(0.,peak),under=max(0.,-trough),
                settle_ms=None if settle==count else (settle+1)*T*1e3 if settle else 0.,
                tail=tail,sat=sat,imin=imin,imax=imax,first_nonpos=first,edge_span=edge,
                maxjump=jump,tv=tv,endV=v,endI=i)

def tune(top):
    G=plant(params(top))[2]
    points=[params(top)]+[params(top,'N',l,r) for _,l,r in TRAIN]
    for method,td in [('PI',[0.]),('PIDf',[60.,140.,260.,400.])]:
        best=None
        valid=0
        total=0
        for kp,ki,kd in product((.025,.05,.1,.2,.4,.8,1.2,1.8),(50,100,200,400,800,1600,3200,5000),td):
            total+=1
            g=(kp/G,ki/G,kd*1e-6/G)
            if not all(good(margins(p,g)) for p in points): continue
            rows=[trial(top,'N',l,r,g,count=2000) for _,l,r in TRAIN]
            if any(y['sat'] or y['imin']<=0 for y in rows): continue
            valid+=1
            val=sum(y['iae'] for y in rows)
            if best is None or val<best['score']:
                best=dict(score=val,g=g,scaled=[kp,ki,kd],iaes=[y['iae'] for y in rows])
        if not best: raise RuntimeError('no admissible controller: '+top+method)
        yield method,dict(**best,valid=valid,total=total)
