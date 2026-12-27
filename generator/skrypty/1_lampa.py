from math import exp

import bpy,bmesh,sys,numpy as np
from math import cos,sin,radians,pi,atan2,hypot
from collections import Counter
from mathutils import Vector as V
from mathutils.bvhtree import BVHTree
W=sys.argv[-1]
bpy.ops.wm.open_mainfile(filepath=W+r"\scan.blend")
A=radians(40);U=V((cos(A),sin(A),0));D=V((-sin(A),cos(A),0));Zv=V((0,0,1))
d=np.load(W+r"\klosz.npz");us,zs,hl,hb=d['us'],d['zs'],d['hl'],d['hb'];X,Z=np.meshgrid(us,zs)
def inside(poly):
    c=np.zeros(X.shape,bool);n=len(poly)
    for i in range(n):
        (x1,y1),(x2,y2)=poly[i-1],poly[i]
        if y1!=y2: c^=((y1>Z)!=(y2>Z))&(X<(x2-x1)*(Z-y1)/(y2-y1)+x1)
    return c
def catm(P,closed,m=12):
    n=len(P);R=[];rng=range(n if closed else n-1)
    for i in rng:
        g=lambda k:P[k%n] if closed else (P[k] if 0<=k<n else ((2*P[0][0]-P[1][0],2*P[0][1]-P[1][1]) if k<0 else (2*P[-1][0]-P[-2][0],2*P[-1][1]-P[-2][1])))
        a,b,c,e=map(np.array,(g(i-1),g(i),g(i+1),g(i+2)))
        l=np.linalg.norm(c-b);ta,te=b-a,e-c
        a=b-ta*min(1,l/max(np.linalg.norm(ta),1e-9));e=c+te*min(1,l/max(np.linalg.norm(te),1e-9))
        for k in range(m):
            t=k/m;R.append(.5*((2*b)+(c-a)*t+(2*a-5*b+4*c-e)*t*t+(3*b-a-3*c+e)*t**3))
    if not closed: R.append(np.array(P[-1]))
    return R
def arc(P,n,closed):
    P=[np.array(p,float) for p in P]
    if closed:P=P+[P[0]]
    s_=np.concatenate([[0],np.cumsum([np.linalg.norm(P[i+1]-P[i]) for i in range(len(P)-1)])])
    t=np.linspace(0,s_[-1],n+1);Q=np.array(P)
    R=np.stack([np.interp(t,s_,Q[:,k]) for k in range(2)],1)
    return R[:-1] if closed else R
# obrysy
ks=bpy.data.objects['ksztalt.001'];m=ks.data
cn=Counter(k for p in m.polygons for k in p.edge_keys);nb={}
for (a,b),v in cn.items():
    if v==1: nb.setdefault(a,[]).append(b);nb.setdefault(b,[]).append(a)
s0=min(nb,key=lambda i:m.vertices[i].co.x);L=[s0];seen={s0};nx=max(nb[s0],key=lambda i:m.vertices[i].co.z)
while nx is not None:
    L.append(nx);seen.add(nx);q=[k for k in nb[L[-1]] if k not in seen];nx=q[0] if q else None
main=[(m.vertices[i].co.dot(U),m.vertices[i].co.z) for i in L]
px=lambda p:(-1.150+p[0]*.000505,.746-p[1]*.000505)
top=[px(p) for p in [(728,74),(790,73),(850,74),(905,81),(960,92)]]
right=[px(p) for p in [(960,92),(1000,110),(1035,146),(1062,190),(1079,235),(1081,265),(1070,286),(1046,298)]]
bot=[px(p) for p in [(1046,298),(1015,304),(940,307),(800,311),(694,312)]]
seam0=[px(p) for p in [(676,312),(704,296),(729,268),(746,238),(754,200),(757,165),(754,130),(745,100),(728,74)]]
seam=[px(p) for p in [(694,312),(696,304),(706,294),(729,268),(746,238),(754,200),(757,165),(754,130),(745,100),(728,74)]]
i1=next(i for i,p in enumerate(main) if p[0]>-.80);i2=max(i for i,p in enumerate(main) if p[0]>-.815)
main=main[:i1]+seam0[::-1]+main[i2+1:]
import json as _j
_o=_j.load(open(sys.argv[-1]+'\\obrys.json'));main=[tuple(p) for p in _o['L']+_o['S']+_o['D']]
bot=bot[:-1]+[tuple(_o['S'][-1])];seam=[tuple(p) for p in _o['S'][::-1]]+[(-.7890,.7046)];top=[seam[-1]]+top[1:]
main_c=catm(main+[main[0]],False)[:-1]
indp=top[:-1]+right[:-1]+bot[:-1]+seam[:-1]
def fit(poly,ox,sx,deg):
    ip=np.array(poly);c0=ip.mean(0);sh=[tuple(c0+(p-c0)*np.array([.97,.93])) for p in ip]
    ok0=inside(sh)&np.isfinite(hl);x=(X-ox)/sx;z=(Z-.648)/.062
    P=[(i,j) for i in range(deg+1) for j in range(5) if i+j<=deg];F=np.stack([x**i*z**j for i,j in P],-1);ok=ok0.copy()
    h=hl;medr=None
    for it in range(30):
        c=np.linalg.lstsq(F[ok],h[ok],rcond=None)[0];r=h-F@c;ok=ok0&(np.abs(r)<max(.0007,.012*.75**it))
    print('S fit rms mm %.3f uzyte %.1f%%'%(r[ok].std()*1000,100*ok.sum()/ok0.sum()))
    f=lambda u,zz:float(sum(ck*((u-ox)/sx)**i*((zz-.648)/.062)**j for ck,(i,j) in zip(c,P)))
    rb=(hb-F@c)[ok0&np.isfinite(hb)];0 and print('S skan auta z lampa vs lampa: mediana mm %.2f'%(np.median(rb)*1000))
    return f
gM=fit(main,-.94,.18,7);gI=fit(indp,-.69,.10,5)
def pos(g,p,dn=0,dD=0):
    u,z=p;e=1e-4;gu=(g(u+e,z)-g(u-e,z))/(2*e);gz=(g(u,z+e)-g(u,z-e))/(2*e)
    q=U*u+Zv*z+D*g(u,z);n=(D-U*gu-Zv*gz).normalized()     # n = do wnetrza auta
    return q+n*dn+D*dD
def inset(O,e):
    n=len(O);R=[]
    for i in range(n):
        t=O[(i+1)%n]-O[i-1];t=t/np.linalg.norm(t);R.append(O[i]+np.array([t[1],-t[0]])*(e[i] if hasattr(e,'__len__') else e))
    return np.array(R)
class M:
    def __init__(s): s.v=[];s.f=[]
    def add(s,p): i=len(s.v);s.v+=[V(q) for q in p];return list(range(i,i+len(p)))
    def br(s,a,b):
        n=len(a)
        for i in range(n): s.f.append((a[i],a[(i+1)%n],b[(i+1)%n],b[i]))
def angs(S,c):
    n=len(S);a=[atan2(p[1]-c[1],p[0]-c[0]) for p in S]
    for i in range(1,n):
        while a[i]-a[i-1]>pi:a[i]-=2*pi
        while a[i]-a[i-1]<-pi:a[i]+=2*pi
    of=np.mean([a[i]+2*pi*i/n for i in range(n)]);u=[.6*a[i]+.4*(of-2*pi*i/n) for i in range(n)]
    for _ in range(10): u=[((u[i-1]+(2*pi if i==0 else 0))+2*u[i]+(u[(i+1)%n]-(2*pi if i==n-1 else 0)))/4 for i in range(n)]
    return u
def circ(T,c,r,g):
    e=1e-4;gu=(g(c[0]+e,c[1])-g(c[0]-e,c[1]))/(2*e);gz=(g(c[0],c[1]+e)-g(c[0],c[1]-e))/(2*e)
    return np.array([(c[0]+r*cos(t)/hypot(1,gu),c[1]+r*sin(t)/hypot(1,gz)) for t in T])
def rims(mm,g,O,ins,TH,dep,tp=0):
    r=None;f0=None
    for e,dd in ((0,dep),(0,dep-.001),(0,dep*.5),(0,.0016),(.0004,.0004),(.0015,0)):
        q=mm.add([pos(g,p,0,dd) for p in inset(O,e+tp*min(1,dd/.0045))])
        if r:mm.br(r,q)
        else:f0=q
        r=q
    I=inset(O,ins);q=mm.add([pos(g,p) for p in I]);mm.br(r,q);rf=q
    b=f0
    for e,dd in ((TH,dep),(TH,dep-.001),(TH,TH+min(.0025,(dep-TH)*.4))):
        q=mm.add([pos(g,p,0,dd) for p in inset(O,e+tp*min(1,dd/.0045))]);mm.br(b,q);b=q
    q=mm.add([pos(g,p,TH) for p in I]);mm.br(b,q)
    return I,rf,q
# ------ GLOWNY KLOSZ
TH=.0028;N=152;
import json
CFG=json.load(open(sys.argv[-1]+'\\parametry.json'))[int(sys.argv[-2])]
def _mk(P,rad):   # wielokat z zaokraglonymi narozami, mm -> m
    P=[np.array(p,float) for p in P];R=[]
    for a,b in zip(P,P[1:]+P[:1]): R+=[a+(b-a)*k/400 for k in range(400)]
    R=np.array(R);L_=np.r_[0,np.cumsum(np.hypot(*np.diff(np.vstack([R,R[:1]]),axis=0).T))];x=np.linspace(0,L_[-1],1600,False);R=np.stack([np.interp(x,L_,np.r_[R[:,q],R[0,q]]) for q in (0,1)],1)
    st_=L_[-1]/1600
    for _ in range(int((rad/st_)**2)): R=(np.roll(R,1,0)+2*R+np.roll(R,-1,0))/4
    return R/1000
MC=_mk(CFG['poly'],CFG['rad']);_c=np.array([0.,0.]);_x,_y=MC.T;_x1,_y1=np.roll(MC,-1,0).T;_k=_x*_y1-_x1*_y;_c=np.array([((_x+_x1)*_k).sum(),((_y+_y1)*_k).sum()])/(3*_k.sum())
MC=MC-_c;CM0=np.array([-.849+_c[0]/1.08,.649+_c[1]/1.01])
_d=np.array(arc(main_c,3000,True));_q=_d-CM0;_a=np.unwrap(np.arctan2(_q[:,1],_q[:,0]))
_da=np.abs(np.diff(np.r_[_a,_a[0]-2*pi]));_ds=np.hypot(*(np.roll(_d,-1,0)-_d).T)
_w=.50*_ds/_ds.sum()+.50*_da/_da.sum();_c=np.r_[0,np.cumsum(_w)];_x=np.interp(np.arange(N)/N*_c[-1],_c,np.arange(3001))
O=np.stack([np.interp(_x,np.arange(3001),np.r_[_d[:,k],_d[0,k]]) for k in (0,1)],1);O=inset(O,CFG['gap']);mm=M();g=gM
I,rf,rb=rims(mm,g,O,0.0042,TH,.012)



def sm(x): x=min(1,max(0,x));return x*x*(3-2*x)
n=N;FR=.0050;DM=CFG['dm'];CM=tuple(CM0);EX=2.4
_e=(g(CM[0]+1e-4,CM[1])-g(CM[0]-1e-4,CM[1]))/2e-4;_f=(g(CM[0],CM[1]+1e-4)-g(CM[0],CM[1]-1e-4))/2e-4;SU,SZ=hypot(1,_e),hypot(1,_f)
# kontur otworu (fizyczny, wzgledem CM) -> R(kat)
def aw(a_): return (a_+pi)%(2*pi)-pi
_pa=np.arctan2(MC[:,1],MC[:,0]);_pr=np.hypot(MC[:,0],MC[:,1]);_o=np.argsort(_pa);_pa,_pr=_pa[_o],_pr[_o]
Rm=lambda a_:np.interp(aw(np.asarray(a_,float)),np.r_[_pa[-1]-2*pi,_pa,_pa[0]+2*pi],np.r_[_pr[-1],_pr,_pr[0]])
def mth(T): r=Rm(T);return np.stack([CM[0]+r*np.cos(T)/SU,CM[1]+r*np.sin(T)/SZ],1)
phy=lambda p:np.stack([(np.asarray(p)[...,0]-CM[0])*SU,(np.asarray(p)[...,1]-CM[1])*SZ],-1)
Od=np.array(arc(list(O),1500,True))
Kr=np.array(inset(O,FR))
for _ in range(6): Kr=(np.roll(Kr,1,0)+2*Kr+np.roll(Kr,-1,0))/4
for i_ in range(n):
    k_=int(np.argmin(np.hypot(Od[:,0]-Kr[i_][0],Od[:,1]-Kr[i_][1])));v_=Kr[i_]-Od[k_];l_=np.linalg.norm(v_)
    if l_<FR:Kr[i_]=Od[k_]+v_/l_*FR
_lo=np.array(sorted([tuple(p) for p in Kr if p[1]<.6135 and p[0]<-.862]));_uu=np.linspace(-1.115,-.80,316);_b=np.interp(_uu,np.r_[_lo[:,0],-.858],np.r_[_lo[:,1],.5955]);_b=np.where(_uu>-.858,.5955,_b);_b[_uu<-1.07]=np.interp(-1.07,_uu,_b)
_b=np.clip(_b-.5955,0,None)
for _ in range(12): _b=(np.r_[_b[0],_b[:-1]]+2*_b+np.r_[_b[1:],_b[-1]])/4
Bf=lambda u:np.interp(u,_uu,_b);ZH=.668;wz=lambda z:np.clip((ZH-z)/(ZH-.5955),0,None)**2
fw=lambda p:np.stack([p[...,0],p[...,1]+Bf(p[...,0])*wz(p[...,1])],-1)
def bw(p):
    z=p[...,1].copy();b=Bf(p[...,0])
    for _ in range(200): z=.5*z+.5*(p[...,1]-b*wz(z))
    return np.stack([p[...,0],z],-1)
K2=bw(Kr);_q=phy(K2);aL=np.unwrap(np.arctan2(_q[:,1],_q[:,0]))
for _ in range(8):
    f_=np.r_[aL[-1]+2*pi,aL,aL[0]-2*pi];aL=(f_[:-2]+2*f_[1:-1]+f_[2:])/4
Cr=mth(aL);C2=bw(Cr);ML=48;G2=np.array([fw(K2*(1-k/ML)+C2*(k/ML)) for k in range(ML+1)])
cr_=lambda p,q:p[...,0]*q[...,1]-p[...,1]*q[...,0]
J_=cr_(np.roll(G2,-1,1)[:-1]-G2[:-1],G2[1:]-G2[:-1]);print('S zagiecia 2D',int((np.sign(J_)!=np.sign(np.median(J_))).sum()))
AL=np.concatenate([np.zeros((1,n)),np.cumsum(np.hypot(*np.moveaxis(np.diff(G2,axis=0),-1,0)),0)]);span=AL[-1]
def path(i_,t): return np.array([np.interp(t*AL[-1,i_],AL[:,i_],G2[:,i_,q]) for q in (0,1)])
# pole zaglebienia
h_=.001;gu=np.arange(-1.125,-.765,h_);gz=np.arange(.580,.716,h_);GX,GZ=np.meshgrid(gu,gz)
def ins(poly):
    c=np.zeros(GX.shape,bool)
    for a_,b_ in zip(np.roll(poly,1,0),poly):
        if a_[1]!=b_[1]: c^=((a_[1]>GZ)!=(b_[1]>GZ))&(GX<(b_[0]-a_[0])*(GZ-a_[1])/(b_[1]-a_[1])+a_[0])
    return c
Ca=mth(np.linspace(0,-2*pi,900,False));inK=ins(Kr);inC=ins(Ca);th_=np.arctan2(GZ-CM[1],GX-CM[0])
_dn=np.linspace(0,-2*pi,720,False);_cm=phy(mth(_dn));_kp=phy(np.array(arc(list(Kr),2000,True)))
_dd=np.array([np.hypot(_kp[:,0]-q[0],_kp[:,1]-q[1]).min() for q in _cm]);_ry=[]
_ka=np.arctan2(_kp[:,1],_kp[:,0]);_kr2=np.hypot(_kp[:,0],_kp[:,1])
for a_,q in zip(_dn,_cm): _ry.append(_kr2[np.argmin(np.abs(aw(_ka-a_)))]-np.hypot(*q))
_ry=np.array(_ry);wa=np.clip((_ry-.016)/.085,0,1)*np.clip((-np.cos(_dn)+.35)/1.0,0,1)
for _ in range(700): wa=(np.roll(wa,1)+2*wa+np.roll(wa,-1))/4
wa/=wa.max();wt=np.interp(aw(th_),aw(_dn)[np.argsort(aw(_dn))],wa[np.argsort(aw(_dn))])
fr0=inK&~inC;ph=np.where(inC,wt,0.);mb=np.zeros_like(ph);LP4=lambda f:(np.roll(f,1,0)+np.roll(f,-1,0)+np.roll(f,1,1)+np.roll(f,-1,1))/4
for it in range(12000): ph=np.where(fr0,LP4(ph),ph);mb=np.where(fr0,LP4(mb)+h_*h_/4,mb)
fd=ph+.62*mb/mb.max();fd/=fd[inK].max();fd=fd**2*(3-2*fd)
if CFG['crease']:   # linia charakteru od czubka lampy do otworu
    a0=np.array(CFG['l0']);a1=np.array(CFG['l1']);t0=(a1-a0)/np.linalg.norm(a1-a0);vv=(GX-a0[0])*(-t0[1])+(GZ-a0[1])*t0[0]
    fd=fd*(1-CFG['crease']*(1-np.sqrt(vv**2+.0035**2)/.030).clip(-.6,1))
    fd/=fd[inK].max()
for _ in range(5): fd=np.where(inK,(LP4(fd)+fd)/2,fd)
_C=np.array(catm([tuple(q) for q in CFG['ch']],False,40));_CS=(_C-np.array(CM))*np.array([SU,SZ]);_Cd=np.r_[0,np.cumsum(np.hypot(*np.diff(_CS,axis=0).T))];_Cd/=_Cd[-1]
_Ob=phy(np.array(arc(main_c,1500,True)))
def chn(p):
    q=phy(np.asarray(p));d_=np.hypot(_CS[:,0]-q[0],_CS[:,1]-q[1]);k_=int(np.argmin(d_));t=_Cd[k_];w=sm(t/.62)*sm((1-t)/.38);e_=float(np.hypot(_Ob[:,0]-q[0],_Ob[:,1]-q[1]).min())
    return CFG['cha']*w*exp(-(d_[k_]/CFG['chw'])**2)*sm((e_-.004)/.014)
def smp(p):
    x=(p[0]-gu[0])/h_;y=(p[1]-gz[0])/h_;a_=int(np.clip(x,0,len(gu)-2));b_=int(np.clip(y,0,len(gz)-2));x-=a_;y-=b_
    return float(fd[b_,a_]*(1-x)*(1-y)+fd[b_,a_+1]*x*(1-y)+fd[b_+1,a_]*(1-x)*y+fd[b_+1,a_+1]*x*y)
# zaokraglenie wlotu z odleglosci od konturu
Mp=np.array(arc([tuple(q) for q in MC],1000,True));Kp_=phy(np.array(arc(list(Kr),2000,True)))
dk=np.array([np.hypot(Kp_[:,0]-q[0],Kp_[:,1]-q[1]).min() for q in Mp]);lt=np.minimum(CFG['lip'],.86*dk)
for _ in range(1500): lt=(np.roll(lt,1)+2*lt+np.roll(lt,-1))/4
lt=np.minimum(lt,.96*dk);print('S odstep otworu od krawedzi mm %.1f, zaokraglenie mm %.1f-%.1f'%(dk.min()*1000,lt.min()*1000,lt.max()*1000))
_ar=abs(np.sum(cr_(Mp,np.roll(Mp,-1,0))))/2*1e4;print('S pole otworu cm2 %.1f (rura 34.2)'%_ar)
def lip(p):
    q=phy(p);D_=np.hypot(Mp[:,0]-q[0],Mp[:,1]-q[1]);k_=int(np.argmin(D_));l_=float(lt[k_]);x=min(1-1e-9,max(0,1-float(D_[k_])/l_));return min(.95*l_+.001,.019)*(1-(1-x**EX)**(1/EX))
LL=np.array([min(1.1*float(lt[int(np.argmin(np.hypot(*(Mp-phy(Cr[k])).T)))]),.74*span[k]) for k in range(n)])
for _ in range(10): LL=np.minimum(LL,(np.roll(LL,1)+2*LL+np.roll(LL,-1))/4)
P3=[[pos(g,p) for p in I]]
for f in (.10,.24,.40,.56,.72,.87):
    P3.append([(lambda p:pos(g,p,DM*smp(p)+lip(p)+chn(p)))(path(k,f*(1-LL[k]/span[k]))) for k in range(n)])
for x in (0,.18,.34,.49,.62,.73,.82,.89,.94,.975,.993):
    P3.append([(lambda p:pos(g,p,DM*smp(p)+lip(p)+chn(p)))(path(k,1-(1-x)*LL[k]/span[k])) for k in range(n)])
kM=len(P3)
c0=pos(g,CM);n0=(pos(g,CM,.001)-c0).normalized();CX=V((CFG['ex'],-1.876,.650));YV=V((0,1,0));H1=.050
mr=Rm(aL);be=np.array(aL)
def ring(t,off,rb_=None):
    p0,p1,p2,p3=c0,c0+n0*H1,CX-YV*H1,CX;c=p0*(1-t)**3+p1*3*t*(1-t)**2+p2*3*t*t*(1-t)+p3*t**3
    ax=((p1-p0)*(1-t)**2+(p2-p1)*2*t*(1-t)+(p3-p2)*t*t).normalized();e2=(Zv-ax*Zv.dot(ax)).normalized();e1=ax.cross(e2)
    if e1.dot(U)<0:e1=-e1
    w=1-sm(t/.85);m_=sm(t/.95)
    return [c+(e1*cos(an)+e2*sin(an))*((float(mr[k])*(1-m_)+.0330*m_)*(1-(1-CFG['th'])*exp(-((t-.33)/.17)**2))+off)+((rb_[k]*w) if rb_ else V()) for k,an in enumerate(aL)]
base=[a_-b_ for a_,b_ in zip(P3[-1],ring(0,0))]
def tub(r,y): return [V((CX.x+r*cos(an),y,CX.z+r*sin(an))) for an in aL]
for k in range(1,19): P3.append(ring(k/18,0,base))
kE=len(P3)-1
for y in (-1.866,-1.850,-1.833,-1.832):P3.append(tub(.0330,y))
_n0=[r[:] for r in P3]
k0=kM-CFG['kb'];k1=kE-1
def _res():
    seg=np.array([[(P3[k+1][q]-P3[k][q]).length for q in range(n)] for k in range(k0,k1)])
    fr=(seg/seg.sum(0)).mean(1);fr=(1-CFG['un'])*fr+CFG['un']/len(fr);tg=np.r_[0,np.cumsum(fr)];tg/=tg[-1]
    for q in range(n):
        c_=[P3[k][q] for k in range(k0,k1+1)];T_=np.r_[0,np.cumsum(seg[:,q])];T_/=T_[-1];X_=np.array([tuple(p) for p in c_])
        from numpy import interp
        for m_ in range(1,len(c_)-1): P3[k0+m_][q]=V([float(interp(tg[m_],T_,X_[:,a_])) for a_ in range(3)])
for rd in range(CFG['rd']):
    for it in range(CFG['sm']):
        N3=[r[:] for r in P3]
        for k in range(k0+1,kE-2):
            f_=min(1,(k-k0)/4)*min(1,(kE-2-k)/3)
            a_=P3[k]
            for q in range(n):
                c_=(a_[q-1]+a_[(q+1)%n])*.5;t_=(a_[(q+1)%n]-a_[q-1]);d_=c_-a_[q]
                N3[k][q]=a_[q]+d_*.5*f_
        # bez kurczenia pierscienia
        for k in range(k0+1,kE-2):
            o_=sum(P3[k],V())/n;o2_=sum(N3[k],V())/n;r1=sum((p-o_).length for p in P3[k]);r2=sum((p-o2_).length for p in N3[k]);N3[k]=[o_+(p-o2_)*(r1/r2) for p in N3[k]]
        P3=N3
    for it in range(CFG['lg']):
        N3=[r[:] for r in P3]
        for k in range(k0+1,kE-2):
            f_=min(1,(k-k0)/3)*min(1,(kE-2-k)/3)
            for q in range(n):
                p_=P3[k][q];d_=(P3[k-1][q]+P3[k+1][q])*.5-p_;N3[k][q]=p_+d_*.5*f_
        P3=N3
    _res()
print('S wygladzenie max mm %.2f'%(1000*max((a_-b_).length for x_,y_ in zip(P3,_n0) for a_,b_ in zip(x_,y_))))
def _pa(r):
    s_=V()
    for a_,b_ in zip(r,r[1:]+r[:1]): s_+=a_.cross(b_)
    return s_.length/2*1e4
_c3=[_pa([p-sum(r,V())/n for p in r]) for r in P3[kM-1:]];print('S pola przekrojow tunelu cm2',[round(x,1) for x in _c3][::2],'min %.1f'%min(_c3))
bm=bmesh.new();vs=[bm.verts.new(p) for r in P3 for p in r]
for k in range(len(P3)-1):
    for q in range(n): bm.faces.new((vs[k*n+q],vs[k*n+(q+1)%n],vs[(k+1)*n+(q+1)%n],vs[(k+1)*n+q]))
bm.normal_update();nr=[v.normal.copy() for v in vs];bm.free()
if nr[n//2].dot(n0)>0:nr=[-x for x in nr]
TW=.0030;BK=[]
for k in range(len(P3)):
    if k==0: BK.append([V(mm.v[q]) for q in rb])
    elif k<=kE: th=TW-.0010*sm((k-kM)/(kE-kM));BK.append([p-nr[k*n+q]*th for q,p in enumerate(P3[k])])
    else: BK.append(tub(.0350,P3[k][0].y))
FQ=lambda L_:[(k*n+q,k*n+(q+1)%n,(k+1)*n+(q+1)%n,(k+1)*n+q) for k in range(L_-1) for q in range(n)]
def selfx(G_):
    F_=FQ(len(G_));T_=BVHTree.FromPolygons([p for r in G_ for p in r],F_);return Counter((x[0]//n,x[1]//n) for x in T_.overlap(T_) if x[0]<x[1] and not set(F_[x[0]])&set(F_[x[1]]))
_ft=BVHTree.FromPolygons([p for r in P3 for p in r],FQ(len(P3)));print('S przod',selfx(P3).most_common(4),'tyl',selfx(BK).most_common(4))
for it in range(CFG['relax']):
    NB=[r[:] for r in BK]
    for k in range(3,kE-1):
        th=TW-.0010*sm((k-kM)/(kE-kM))
        for q in range(n):
            c=(BK[k-1][q]+BK[k+1][q]+BK[k][q-1]+BK[k][(q+1)%n])*.125+BK[k][q]*.5;h=_ft.find_nearest(c)
            if h[0] and h[3]<th*.9:
                d_=c-h[0];c=h[0]+d_.normalized()*th*.9 if d_.length>1e-5 and d_.dot(BK[k][q]-h[0])>0 else BK[k][q]
            NB[k][q]=c
    BK=NB
np.savez(sys.argv[-1]+'\\tyl.npz',BK=np.array([[tuple(p) for p in r] for r in BK]),kE=kE)
qf,qb=rf,rb
for r in P3[1:]: q=mm.add(r);mm.br(qf,q);qf=q
for r in BK[1:]: q=mm.add(r);mm.br(qb,q);qb=q
mm.br(qf,qb)
_v=[_ft.find_nearest(p)[3]*1000 for r in BK[1:] for p in r];print('S scianka mm min %.2f med %.2f'%(min(_v),np.median(_v)))
# ------ KIERUNKOWSKAZ
mi=M();g=gI
sd=[arc(catm(x,False),n,False) for x,n in ((top,14),(right,14),(bot,14),(seam,14))]
O2=np.concatenate([x[:-1] for x in sd]);O2=inset(O2,.0005)
_w=np.clip(np.minimum(np.arange(56)-8,31-np.arange(56))/4,0,1)[:,None];BEST=None
_far=inset(O2,.0015);O2=O2+(_far-O2)*_w
I2,f2,b2=rims(mi,g,O2,.0034+.0032*_w[:,0],.0024,.0062,.0034*_w[:,0]);k=14
for ids,dn in ((f2,0),(b2,.0024)):
    G={}
    for i in range(k): G[(i,0)]=i;G[(k,i)]=k+i;G[(k-i,k)]=2*k+i;G[(0,k-i)]=3*k+i
    P2={a_:I2[v] for a_,v in G.items()};ID={a_:ids[v] for a_,v in G.items()}
    for i in range(1,k):
        for j in range(1,k):
            a,b=i/k,j/k
            P2[(i,j)]=(1-b)*P2[(i,0)]+b*P2[(i,k)]+(1-a)*P2[(0,j)]+a*P2[(k,j)]-((1-a)*(1-b)*P2[(0,0)]+a*(1-b)*P2[(k,0)]+(1-a)*b*P2[(0,k)]+a*b*P2[(k,k)])
    for i in range(1,k):
        for j in range(1,k): ID[(i,j)]=mi.add([pos(g,P2[(i,j)],dn)])[0]
    for i in range(k):
        for j in range(k): mi.f.append((ID[(i,j)],ID[(i+1,j)],ID[(i+1,j+1)],ID[(i,j+1)]))
col=bpy.data.collections.new('WLOT_OEM');bpy.context.scene.collection.children.link(col)
def make(name,q):
    me=bpy.data.meshes.new(name);me.from_pydata([tuple(p) for p in q.v],[],q.f);bm=bmesh.new();bm.from_mesh(me);bmesh.ops.recalc_face_normals(bm,faces=bm.faces);bm.to_mesh(me);bm.free()
    for p in me.polygons:p.use_smooth=True
    me.materials.append(bpy.data.materials['wlot.001']);o=bpy.data.objects.new(name,me);col.objects.link(o);x=o.modifiers.new('Subsurf','SUBSURF');x.levels=1;x.render_levels=2;return o
o1=make(CFG['name'],mm);o2=make(CFG['name']+'_kierunkowskaz',mi);o2.parent=o1

pz=np.load(W+r"\poza.npz");R_,t_=pz['R'],pz['t'];TR=lambda p:V((R_@np.array(p)+t_).tolist())
for o in (o1,o2):
    for v in o.data.vertices:v.co=TR(v.co)
    o.data.update()
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
sb_=bpy.data.objects['budabezlampy'];m_=sb_.data;m_.calc_loop_triangles();a=np.empty(len(m_.vertices)*3,np.float32);m_.vertices.foreach_get('co',a);a=a.reshape(-1,3);Mw=np.array(sb_.matrix_world);a=a@Mw[:3,:3].T+Mw[:3,3]
tt=np.empty(len(m_.loop_triangles)*3,np.int32);m_.loop_triangles.foreach_get('vertices',tt);BC=BVHTree.FromPolygons(a.tolist(),tt.reshape(-1,3).tolist())
B1=BVHTree.FromObject(o1,dg);dn_=V((0,0,-1))
mu=M();CR=[]
ph=radians(15.3);ex=V((cos(ph),sin(ph),0));ey=V((-sin(ph),cos(ph),0))
def grid_plane(c,x0,x1,y0,y1):
    P=[]
    for i in np.linspace(x0,x1,13):
        for j in np.linspace(y0,y1,11):
            p=c+ex*float(i)+ey*float(j);h=BC.ray_cast(V((p.x,p.y,.745)),dn_,.05)
            if h[0]:P.append((i,j,h[0].z))
    P=np.array(P);k=np.ones(len(P),bool)
    for _ in range(8):
        A_=np.c_[np.ones(k.sum()),P[k,:2]];c_=np.linalg.lstsq(A_,P[k,2],rcond=None)[0];r=P[:,2]-np.c_[np.ones(len(P)),P[:,:2]]@c_;k=np.abs(r)<.0008
    return c_
def arm(name,cx,cy,TK,zl,hw,rib,dv):
    c=V((cx,cy,0));y0,y1=-.012,.010
    f=grid_plane(c,-.010,.010,-.007,.007);print('S',name,'pas z mm %.1f nachylenie %.1f/%.1f st'%(f[0]*1000,np.degrees(f[1]),np.degrees(f[2])))
    zz=lambda i,j:f[0]+f[1]*i+f[2]*j+.0004
    X5=np.linspace(-hw,hw,5);Y5=np.linspace(y0,y1,5)
    lp=[(X5[i],y0) for i in range(4)]+[(hw,Y5[i]) for i in range(4)]+[(X5[4-i],y1) for i in range(4)]+[(-hw,Y5[4-i]) for i in range(4)]
    rh,el=.0034,.0025;ho=[]
    for (x,y) in lp:
        t=atan2(y-(y0+y1)/2*0,x);ho.append((rh*cos(t),rh*sin(t)+(el if y>1e-6 else (-el if y<-1e-6 else 0))))
    mid=[((x*.45+a_*.55),(y*.45+b_*.55)) for (x,y),(a_,b_) in zip(lp,ho)]
    lev={}
    for lv,dz in (('b',0),('t',TK)):
        lev[lv]=[mu.add([c+ex*float(x)+ey*float(y)+Zv*float(zz(x,y)+dz) for x,y in L_]) for L_ in (lp,mid,ho)]
        mu.br(lev[lv][0],lev[lv][1]);mu.br(lev[lv][1],lev[lv][2])
    hm=mu.add([c+ex*float(x)+ey*float(y)+Zv*float(zz(x,y)+TK/2) for x,y in ho]);mu.br(lev['b'][2],hm);mu.br(hm,lev['t'][2])
    o,i_=lev['b'][0],lev['t'][0]
    for k in range(4,16): mu.f.append((o[k],o[(k+1)%16],i_[(k+1)%16],i_[k]))
    for L_ in ('b','t'):
        for k in range(16): CR.append((lev[L_][2][k],lev[L_][2][(k+1)%16],.9))
        for k in range(4,16): CR.append((lev[L_][0][k],lev[L_][0][(k+1)%16],.6))
    ring=[i_[k] for k in range(5)]+[o[k] for k in range(4,-1,-1)]
    st=[mu.v[q].copy() for q in ring]
    # droga do tylnej scianki klosza, kazda wlosc osobno
    end=[]
    for q,p in enumerate(st):
        top=q<5;z=zl+(TK/2 if top else -TK/2);h=B1.ray_cast(V((p.x,p.y,z)),dv,.35)
        # pomin krociec: bierz ostatnie trafienie przed licem
        org=V((p.x,p.y,z));H=[];oo=org.copy()
        while True:
            h=B1.ray_cast(oo,dv,.35)
            if not h[0]:break
            H.append(h[0]);oo=h[0]+dv*1e-4
        assert H,(name,q,tuple(p))
        end.append(H[-1]-dv*.0014)
    K=14;prev=ring
    for k in range(1,K+1):
        t=k/K;S=sm(min(1,t/.80));pts=[]
        for p,e in zip(st,end):
            x=p.x+(e.x-p.x)*t;y=p.y+(e.y-p.y)*t;pts.append(V((x,y,p.z+(e.z-p.z)*S)))
        q=mu.add(pts);mu.br(prev,q)
        for j in (0,4,5,9): CR.append((prev[j],q[j],.6))
        prev=q
    for k in range(4): mu.f.append((prev[k],prev[k+1],prev[8-k],prev[9-k]))
    if rib:
        secs=[]
        for k in range(0,9):
            t=.30+.70*k/8;S=sm(min(1,t/.80));pm=(st[7]);em=end[7];x=pm.x+(em.x-pm.x)*t;y=pm.y+(em.y-pm.y)*t;z=pm.z+(em.z-pm.z)*S
            hgt=.004+.026*(k/8)**1.3
            row=[V((x,y,z+.0012-(hgt+.0012)*j/3)) for j in range(4)]
            secs.append(row)
        loop=[]
        for row in secs: loop.append(mu.add([p+ex*.002 for p in row]+[p-ex*.002 for p in row[::-1]]))
        for a_,b_ in zip(loop,loop[1:]): mu.br(a_,b_)
        for l in (loop[0],loop[-1]):
            for j in range(3): mu.f.append((l[j],l[j+1],l[6-j],l[7-j]))
    return [mu.v[q] for q in prev]
eA=arm('A',.3965,-1.9415,.0045,.6940,.013,False,-ey)
eB=arm('B',.6165,-1.880,.0045,.6930,.014,False,V((-.06,-1,0)).normalized())
# podparcie dolne
fc=V((.533,-1.925,0));P=[]
for i in np.linspace(-.013,.013,14):
    for j in np.linspace(-.03,.02,20):
        p=fc+ex*float(i)+ey*float(j);h=BC.ray_cast(V((p.x,p.y,.62)),dn_,.08)
        if h[0]:P.append(h[0].z)
zf=max(P)+.0005;print('S podparcie z mm %.1f (najwyzszy punkt nadwozia %.1f)'%(zf*1000,max(P)*1000))
sec=[(x,.0045) for x in np.linspace(-.013,.013,5)]+[(x,0) for x in np.linspace(.013,-.013,5)]
prev=None;K=16
back=fc+ey*.020
endp=[]
for x,dz in sec:
    oo=V((back.x,back.y,.6005+dz))+ex*float(x);H=[]
    while True:
        h=B1.ray_cast(oo,-ey,.35)
        if not h[0]:break
        H.append(h[0]);oo=h[0]-ey*1e-4
    endp.append(H[-1]+ey*.0014)
for k in range(K+1):
    t=k/K;S=sm((t-.42)/.45);pts=[]
    for (x,dz),e in zip(sec,endp):
        p=back+ex*float(x);pts.append(V((p.x+(e.x-p.x)*t,p.y+(e.y-p.y)*t,(zf+dz)*(1-S)+e.z*S)))
    q=mu.add(pts)
    if prev:
        mu.br(prev,q)
        for j in (0,4,5,9):CR.append((prev[j],q[j],.6))
    if k in (0,K):
        for j in range(4): mu.f.append((q[j],q[j+1],q[8-j],q[9-j]))
    prev=q
fi=M()
if CFG['fins']:
    p0,p1,p2,p3=c0,c0+n0*H1,CX-YV*H1,CX;e2_=(Zv-n0*Zv.dot(n0)).normalized();e1_=n0.cross(e2_);e1_=-e1_ if e1_.dot(U)<0 else e1_
    TRd=lambda v_:(TR(v_)-TR(V((0,0,0)))).normalized();B1f=BVHTree.FromObject(o1,dg);K_=7;ch=.034
    up_=[ch*(1-cos(pi*q/K_))/2 for q in range(K_+1)];hh_=[max(.15,sin(pi*(q/K_)**.75))*.0022 for q in range(K_+1)]
    fo=[(h1,q) for h1,q in zip(hh_,up_)]+[(-h1,q) for h1,q in zip(hh_[::-1],up_[::-1])]
    for ofx,ofy,ang,dp in CFG['fins']:
        al=radians(ang);sp1=e1_*cos(al)+e2_*sin(al);sp2=-e1_*sin(al)+e2_*cos(al);Q=[]
        for h1,q in fo:
            org=TR(c0+n0*(dp/1000+q)+e1_*(ofx/1000)+e2_*(ofy/1000)+sp2*h1);o_=[]
            for sg in (-1,1):
                dr=TRd(sp1*sg);h=B1f.ray_cast(org,dr,.25);o_.append(h[0]+dr*.0012 if h[0] else None)
            Q.append(o_)
        if any(x is None for o_ in Q for x in o_): print('S lotka pominieta',CFG['name'],ofx,ofy,sum(x is None for o_ in Q for x in o_));continue
        rg=[fi.add([a_.lerp(b_,k/12) for a_,b_ in Q]) for k in range(13)];nn=len(fo)
        for a_,b_ in zip(rg,rg[1:]):fi.br(a_,b_)
        for r_ in (rg[0],rg[-1]):
            for q in range(nn//2-1):fi.f.append((r_[q],r_[q+1],r_[nn-2-q],r_[nn-1-q]))
if fi.f: o4=make(CFG['name']+'_lotki',fi);o4.parent=o1
o3=make(CFG['name']+'_mocowania',mu);o3.parent=o1
at=o3.data.attributes.new('crease_edge','FLOAT','EDGE');ek={tuple(sorted(e.vertices)):e.index for e in o3.data.edges}
for a_,b_,w in CR:
    k=tuple(sorted((a_,b_)))
    if k in ek: at.data[ek[k]].value=w
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get()
T3=None
for o in (o1,o2,o3)+((o4,) if fi.f else ()):
    e=o.evaluated_get(dg);b=BVHTree.FromObject(o,dg);me=e.to_mesh();F=[set(p.vertices) for p in me.polygons]
    E=Counter(k for p in me.polygons for k in p.edge_keys);ne=[x for x in b.overlap(b) if x[0]<x[1] and not F[x[0]]&F[x[1]]]
    h=b.overlap(BC)
    print('S',o.name,'baza',dict(Counter(len(p.vertices) for p in o.data.polygons)),'mod',dict(Counter(map(len,F))),'brzeg',sum(v==1 for v in E.values()),'nonman',sum(v>2 for v in E.values()),'SI',len(ne),Counter(tuple(round(round(q/.02)*.02,2) for q in me.polygons[x[0]].center) for x in ne).most_common(4),'KOL',len(h),Counter(tuple(round(round(q/.01)*.01,2) for q in me.polygons[x[0]].center) for x in h).most_common(8))
    if o is o3:T3=b
B1=BVHTree.FromObject(o1,dg);bad=0;n_=0
for t in np.linspace(.0,1,40):
    p0,p1,p2,p3=c0,c0+n0*H1,CX-YV*H1,CX;c=TR(p0*(1-t)**3+p1*3*t*(1-t)**2+p2*3*t*t*(1-t)+p3*t**3)
    for g_ in np.linspace(0,2*pi,48,False):
        dr=V((cos(g_),0,sin(g_)));h1=B1.ray_cast(c,dr,.1);h3=T3.ray_cast(c,dr,.1);n_+=1
        if h1[0] and h3[0] and h3[3]<h1[3]-1e-5:bad+=1
print('S mocowania wystajace do kanalu:',bad,'z',n_)
lic=0
for q in o3.evaluated_get(dg).to_mesh().vertices:
    h=B1.ray_cast(q.co-D*.03,D,.0299)
print('S laczy klosz',len(T3.overlap(B1))>0,'kierunkowskaz',len(T3.overlap(BVHTree.FromObject(o2,dg)))>0)
bpy.ops.wm.save_as_mainfile(filepath=W+'\\'+CFG['name']+'.blend')
sc=bpy.context.scene;cam=bpy.data.objects.new('CAM',bpy.data.cameras.new('CAM'));sc.collection.objects.link(cam);sc.camera=cam;cam.data.lens=85
sc.render.engine='BLENDER_WORKBENCH';S=sc.display.shading;S.light='STUDIO';S.show_cavity=True;S.cavity_type='BOTH';S.color_type='OBJECT';sc.render.resolution_x=1000;sc.render.resolution_y=560
o1.color=(.30,.30,.33,1);o2.color=(.95,.75,.45,1);o3.color=(.25,.8,.35,1);bpy.data.objects['budabezlampy'].color=(.45,.6,.8,1)
def shot(name,T,d,dist,vis):
    for o in bpy.data.objects:
        if o.type=='MESH': o.hide_render=not(o.name in vis)
    v=V(d).normalized();cam.location=V(T)+v*dist;cam.rotation_euler=(-v).to_track_quat('-Z','Y').to_euler();sc.render.filepath=W+"\\"+name;bpy.ops.render.render(write_still=True)
w6=[o1.name,o2.name,o3.name]+([o4.name] if fi.f else [])
if fi.f:o4.color=(.85,.12,.08,1)
Tt=(.53,-1.95,.655)
S.light='MATCAP';S.studio_light='metal_carpaint.exr' if 0 else S.studio_light
shot('s_f.png',Tt,(.30,-1,.08),1.25,w6);shot('q_'+CFG['name']+'.png',Tt,(-.45,-1,.25),1.25,w6);shot('s_r.png',Tt,(1.0,-1,.30),1.25,w6);S.light='STUDIO'
shot('u_car.png',Tt,(.35,-1,1.1),1.35,w6+['budabezlampy']);shot('u_back.png',Tt,(-.25,1,.45),1.35,w6);shot('v_'+CFG['name']+'.png',Tt,(.4,-1,.15),1.35,w6+['budabezlampy'])
print('S GOTOWE')
