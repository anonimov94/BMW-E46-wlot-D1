import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from shapely.geometry import Polygon,LineString,Point,box
from shapely import affinity as af
from math import *
# ---- obrys ze skanu (u,z) -> mm
K=[(-1.095,.647),(-1.087,.66),(-1.078,.671),(-1.069,.681),(-1.06,.687),(-1.034,.696),(-.996,.701),(-.952,.704),(-.907,.706),(-.87,.708),(-.845,.708)]
px=lambda x,y:(-1.150+x*.000505,.746-y*.000505)
seam=[px(*p) for p in [(676,312),(704,296),(729,268),(746,238),(754,200),(757,165),(754,130),(745,100),(728,74)]]
B=[(-.827,.592),(-.849,.59),(-.869,.591),(-.886,.593),(-.896,.596),(-.905,.601),(-.913,.604),(-.924,.605),(-.934,.605),(-.943,.605),(-.952,.605),(-.963,.604),(-.973,.6),(-.98,.595),(-.991,.59),(-1.013,.586),(-1.033,.59),(-1.044,.595),(-1.051,.6),(-1.061,.603),(-1.078,.604),(-1.095,.604),(-1.115,.604),(-1.108,.621),(-1.102,.634)]
mm=lambda P:np.array([((u+1.115)*1000,(z-.586)*1000) for u,z in P])
def cat(P,closed=True,m=14):
    P=np.asarray(P,float);n=len(P);R=[]
    for i in range(n if closed else n-1):
        g=lambda k:P[k%n] if closed else P[min(max(k,0),n-1)]
        a,b,c,d=g(i-1),g(i),g(i+1),g(i+2);l=np.linalg.norm(c-b)
        ta,td=b-a,d-c;ta=ta*min(1,l/max(np.linalg.norm(ta),1e-9));td=td*min(1,l/max(np.linalg.norm(td),1e-9));a,d=b-ta,c+td
        for t in np.arange(m)/m:R.append(.5*(2*b+(c-a)*t+(2*a-5*b+4*c-d)*t*t+(3*b-a-3*c+d)*t**3))
    return np.array(R)
corner=22
from obrys import *
L=np.vstack([cat(R_LEWA+R_SZEW+R_DOL+[R_LEWA[0]],False),[R_LEWA[0]]]);LAMP=Polygon(L).buffer(0)
S=[tuple(p) for p in mm([px(x*1.0/1.0099*1.0,y/1.0099) for x,y in [(790,73),(850,74),(905,81),(960,92),(1000,110),(1035,146),(1062,190),(1079,235),(1081,265),(1070,286),(1046,298),(1015,304),(940,307),(800,311)]])]
sz=cat(R_SZEW,False)
IND=Polygon(np.vstack([cat([(326,121.4)]+[p for p in S if 1]+[(303,1.2)],False),[(303,1.2)],np.array(R_SZEW)[::-1]])).buffer(0).difference(LAMP.buffer(.9)).buffer(-.3).buffer(.3)
IND=max(getattr(IND,'geoms',[IND]),key=lambda g:g.area)
def rd(P,r=6,rc=None):
    q=Polygon(P).buffer(0);rc=r if rc is None else rc
    return q.buffer(-r,quad_segs=24).buffer(r,quad_segs=24).buffer(rc,quad_segs=24).buffer(-rc,quad_segs=24)
sp=lambda P:Polygon(cat(P)).buffer(0)
el=lambda cx,cz,a,b,rot=0:af.rotate(af.scale(Point(cx,cz).buffer(1,quad_segs=90),a,b),rot,origin=(cx,cz))
arcp=lambda cx,cz,r,a,b,n=30:[(cx+r*cos(radians(t)),cz+r*sin(radians(t))) for t in np.linspace(a,b,n)]
def ray(*p):return LineString(p)
# --- koncepty: nazwa, opis, otwor, lotki, dodatki, przekroj(lip mm, gardziel, przesuniecie)
C=[]
def add(n,o,sh,v=(),x=(),lip=14,th=1.0,bulb=0):C.append(dict(n=n,o=o,sh=sh,v=list(v),x=list(x),lip=lip,th=th,bulb=bulb))
add('KROPLA','Profil kropli wody, pełny łuk od strony koła',sp([(128,54),(170,76),(222,97),(272,103),(306,88),(318,62),(306,36),(272,21),(222,29),(170,43)]),lip=18)
nac=lambda t:7+40*(3*t*t-2*t**3)
ts=np.linspace(0,1,24)
add('NACA','Zatopiony wlot lotniczy: ścianki rozchylają się w głąb',rd([(112+190*t,61+nac(t)*.98) for t in ts]+[(312,108),(312,16)]+[(112+190*t,61-nac(t)*.98) for t in ts[::-1]],5),lip=8)
add('LEJ','Eliptyczna trąbka, największy promień krawędzi',el(262,61,52,42),lip=24)
add('OSTRZE','Klin z czubkiem w osi napływu',rd([(120,54),(222,98)]+arcp(270,60,43,66,-68)+[(238,21)],3.5),lip=13)
add('KAMM','Łagodny nos i pionowe ścięcie jak w prototypach z Le Mans',rd(list(cat([(300,108),(250,104),(196,94),(158,76),(146,60),(158,43),(196,27),(250,17),(296,16)],False))+[(296,16),(314,24),(320,96),(300,108)],5),lip=16)
add('BUMERANG','Skośna strzała, krawędź cofnięta jak skrzydło',rd(list(cat([(140,102),(210,106),(280,104),(320,62),(280,18),(196,20)],False))+list(cat([(196,20),(236,40),(244,61),(214,84),(140,102)],False)),3,8),lip=12)
gate=rd([(178,48),(208,98)]+arcp(272,60,42,70,-68)+[(218,24)],6)
add('SPLITTER','Szczelina odcina powolne powietrze przy panelu',gate,x=[('slot',rd([(158,44),(192,102),(199,102),(165,44)],3))],lip=11)
add('KASKADA','Zakrzywione łopatki skręcają strugę do rury',sp([(150,36),(158,70),(186,98),(240,103),(294,102),(318,66),(300,22),(230,20),(176,22)]),v=[cat([(182+k*27,22),(188+k*27,58),(206+k*27,104)],False) for k in range(4)],lip=12)
add('SKRZELA','Trzy cienkie lotki równoległe do skosu lampy',rd([(168,36),(206,102)]+arcp(270,60,42,66,-70)+[(220,20)],8),v=[ray((196+k*26,14),(248+k*26,112)) for k in range(3)],lip=13)
add('DELTA','Wklęsłe krawędzie jak skrzydło Concorde',rd(list(cat([(104,59),(160,69),(206,86),(248,104),(290,107)],False))+arcp(284,62,38,62,-62)+list(cat([(290,16),(248,19),(206,34),(160,50),(104,59)],False)),2.5,14),lip=11)
tb=[]
for t in np.linspace(0,1,120): tb.append((176+22*t+5.5*sin(2*pi*4*t),24+74*t))
add('WIELORYB','Falista krawędź natarcia jak płetwa humbaka',rd(tb+list(cat([(204,99),(250,104),(296,100),(320,62),(300,22),(250,18),(186,23)],False)),2.5),lip=15)
add('VENTURI','Przewężenie w tunelu przyspiesza strugę',sp([(138,62),(146,86),(186,99),(250,105),(302,103),(320,62),(300,20),(250,18),(186,24),(146,38)]),lip=20,th=.78)
sw=[]
for k in range(7):
    a0=2*pi*k/7;sw.append(np.array([(264+r*cos(a0+(r-14)/46*1.15),61+r*sin(a0+(r-14)/46*1.15)) for r in np.linspace(13,52,20)]))
add('TURBINA','Łopatki kierujące nadają strudze lekki wir',el(264,61,45,43),v=sw,x=[('hub',el(264,61,13,13))],lip=15,bulb=13)
add('STOŻEK','Centralny stożek jak we wlotach myśliwców',el(262,61,50,43),x=[('spike',el(262,61,21,20))],lip=12,bulb=20)
cr=Polygon(arcp(262,62,54,118,-118,90)).union(box(262,8,320,116)).intersection(LAMP.buffer(-11)).buffer(0)
moon=LAMP.buffer(-12).intersection(box(170,0,400,200)).difference(el(196,64,66,62)).buffer(-4).buffer(4)
moon=max(getattr(moon,'geoms',[moon]),key=lambda g:g.area)
add('SIERP','Sierp równoległy do linii kierunkowskazu',moon,lip=12)
add('PODCIĘCIE','Wysoki wlot i podcięty dół jak sekcje boczne F1',sp([(128,80),(150,97),(220,103),(296,106),(318,82),(300,57),(230,58),(160,66)]),x=[('under',[(150,54),(220,40),(300,32)]),('under',[(160,42),(226,28),(298,20)])],lip=16)
tz=[];C_=0
add('REKIN','Prosta górna krawędź, dół otwarty jak paszcza',rd(list(cat([(116,95),(200,102),(296,107),(320,74),(302,24),(262,18),(226,34),(180,68),(116,95)],False)),2.5,10),lip=13)
hx=rd([(160,60),(188,99),(296,106),(318,62),(296,18),(188,21)],5)
hs=[]
R=11.5
for i in range(-9,10):
    for j in range(-9,10):
        x=240+i*R*1.5;y=61+(j+.5*(i%2))*R*sqrt(3);hs.append(np.array([(x+R*cos(k*pi/3),y+R*sin(k*pi/3)) for k in range(7)]))
add('PLASTER','Kratka ulowa prostuje strugę, chroni przed kamieniami',hx,v=hs,lip=12)
add('PARALELA','Krawędź w stałym odstępie od obrysu Twojej lampy',LAMP.buffer(-14,quad_segs=24).intersection(Polygon([(148,-20),(196,140),(400,140),(400,-20)])).buffer(-6).buffer(6),lip=13)
add('SZCZELINA','Długa szczelina, powietrze klei się do górnej ścianki',sp([(64,66),(84,84),(160,94),(240,100),(300,102),(318,78),(300,56),(236,50),(150,50),(84,54)]),lip=17)
assert len(C)==20
# ---- geometria pomocnicza
APIPE=pi*33**2/100;T=np.linspace(0,1,41);sm=lambda t:t*t*(3-2*t)
def rs(poly,n=240,c=None):
    c=c or (poly.representative_point().x,poly.representative_point().y);r=np.array(poly.exterior.coords)
    if not poly.exterior.is_ccw:r=r[::-1]
    d=np.r_[0,np.cumsum(np.hypot(*np.diff(r,axis=0).T))];x=np.linspace(0,d[-1],n,False);r=np.stack([np.interp(x,d,r[:,k]) for k in(0,1)],1)
    k=int(np.argmin(np.abs(np.arctan2(r[:,1]-c[1],r[:,0]-c[0]))));return np.roll(r,-k,0)
EXIT=np.array([(340+25.3*cos(a),64+33*sin(a)) for a in np.linspace(0,2*pi,240,False)])
cm=LinearSegmentedColormap.from_list('v',['#2F6FB3','#2FA7A0','#F2B134','#E2542B'])
pp=lambda P:Path(np.vstack([P,P[:1]]),closed=True)
def patch(ax,poly,**k):
    for g in getattr(poly,'geoms',[poly]):
        if g.area>0:
            v=[np.array(g.exterior.coords)]+[np.array(i.coords) for i in g.interiors];ax.add_patch(PathPatch(Path.make_compound_path(*[Path(q,closed=True) for q in v]),**k))
    return ax.patches[-1]
face=np.array([(342,-2111),(400,-2089),(450,-2070),(510,-2046),(570,-2022),(620,-2006),(662,-1994)],float)
FX=np.linspace(342,662,400);FY=np.interp(FX,cat(face,False)[:,0],cat(face,False)[:,1]);FU=FX*cos(radians(40))+FY*sin(radians(40))+1115
def world(X):return np.array([np.interp(X,FU,FX),np.interp(X,FU,FY)])
plt.rcParams['font.family']='DejaVu Sans'
W_,H_=4,5;CW,CH=9.4,8.0
fig=plt.figure(figsize=(W_*CW,H_*CH+2.3),dpi=100,facecolor='#EEF0F2');FW,FH=fig.get_size_inches()
fig.text(.6/FW,1-.85/FH,'20 kształtów tunelu wlotu, BMW E46, lewy reflektor',fontsize=46,weight='bold',color='#15181C',va='center')
fig.text(.6/FW,1-1.65/FH,'Obrys lampy ze skanu. U góry widok od frontu, u dołu schemat przekroju z góry. Kolor strug: prędkość względem rury, szacunek z pola przekroju (nie CFD).',fontsize=25,color='#4A525B',va='center')
cax=fig.add_axes([1-8.2/FW,1-1.02/FH,7.4/FW,.32/FH]);cax.imshow(np.linspace(0,1,256)[None],aspect='auto',cmap=cm);cax.axis('off')
fig.text(1-8.2/FW,1-.45/FH,'wolno',fontsize=22,color='#4A525B',va='center');fig.text(1-.8/FW,1-.45/FH,'szybko',fontsize=22,color='#4A525B',va='center',ha='right')
rep=[]
for i,c in enumerate(C):
    ox=(i%W_)*CW+.3;oy=FH-2.3-(i//W_+1)*CH+.15;w=CW-.6+.3;w=CW-.4;h=CH-.35
    bg=fig.add_axes([ox/FW,oy/FH,w/FW,h/FH]);bg.set_facecolor('white');bg.set_xticks([]);bg.set_yticks([]);[s.set_color('#D3D8DD') for s in bg.spines.values()]
    sh=c['sh'];sh=sh.intersection(LAMP.buffer(-10,quad_segs=24)).buffer(-2).buffer(2);sh=max(getattr(sh,'geoms',[sh]),key=lambda g:g.area)
    blk=[g for k,g in c['x'] if k in('hub','spike')];A=(sh.area-sum(g.area for g in blk))*1.07/100
    marg=LAMP.exterior.distance(sh.exterior) if LAMP.contains(sh) else -1
    fig.text((ox+.3)/FW,(oy+h-.5)/FH,'%d'%(i+1),fontsize=40,weight='bold',color='#E2542B',va='center')
    fig.text((ox+1.35)/FW,(oy+h-.5)/FH,c['n'],fontsize=32,weight='bold',color='#15181C',va='center')
    fig.text((ox+w-.3)/FW,(oy+h-.5)/FH,'%.0f cm²  ×%.1f rury'%(A,A/APIPE),fontsize=23,color='#15181C',va='center',ha='right')
    fig.text((ox+.3)/FW,(oy+h-1.12)/FH,c['o'],fontsize=20.5,color='#4A525B',va='center')
    # front
    fw=w-.4;ax=fig.add_axes([(ox+.2)/FW,(oy+3.2)/FH,fw/FW,2.95/FH]);ax.set_xlim(-6,426);ax.set_ylim(-10,-10+432*2.95/fw);ax.axis('off')
    patch(ax,IND,fc='#F3E3C6',ec='#8A7A5C',lw=1.8);lp=patch(ax,LAMP,fc='#C9CED4',ec='none')
    M=rs(sh);O=rs(LAMP,240,tuple(sh.centroid.coords[0]))
    # panel: przejscie ku otworowi (cieniowanie + warstwice)
    ang=lambda P,cc:np.unwrap(np.arctan2(P[:,1]-cc[1],P[:,0]-cc[0]))
    dl=np.linspace(0,1,15)[1:-1]
    gx,gy=np.meshgrid(np.linspace(-2,352,355),np.linspace(-2,124,127))
    import shapely
    pt=shapely.points(gx,gy);dm=shapely.distance(pt,sh);do=shapely.distance(pt,LAMP.exterior);f=do/(do+dm+1e-6);inside=shapely.contains(LAMP,pt)
    lip=1/(1+(dm/ (c['lip']*.75))**2);dep=np.where(inside,.62*sm(np.clip(f,0,1))*np.clip(np.minimum(do/30,1),0,1)+.38*lip,0)
    im=ax.imshow(dep,extent=(-2,352,-2,124),origin='lower',cmap=LinearSegmentedColormap.from_list('p',['#D5D9DE','#AEB5BD','#6E7680']),vmin=0,vmax=1,zorder=1.5,interpolation='bilinear');im.set_clip_path(lp)
    dd=np.where(inside,dep,np.nan);cs=ax.contour(gx,gy,dd,levels=np.linspace(.1,.9,8),colors='white',linewidths=.9,alpha=.55,zorder=2);cs.set_clip_path(lp)
    for k,g in c['x']:
        if k=='slot':patch(ax,g,fc='#23282E',ec='#15181C',lw=1.4,zorder=4)
        if k=='under':q=cat(g,False);ax.plot(q[:,0],q[:,1],color='#59616A',lw=2.4,zorder=3)
    # tunel: kolejne przekroje ku rurze
    mp=patch(ax,sh,fc='#5A626B',ec='none',zorder=4)
    for t in np.linspace(0,1,34)[1:]:
        q=M+(EXIT-M)*sm(t);z=.36*(1-t)**1.2+.05;pa=PathPatch(pp(q),fc=(z,z+.02,z+.045),ec=(z+.13,)*3 if int(round(t*33))%5==0 else 'none',lw=.9,zorder=4.1);ax.add_patch(pa);pa.set_clip_path(mp)
    for v in c['v']:
        ls=v if isinstance(v,LineString) else LineString(v);ls=ls.intersection(sh)
        for g in getattr(ls,'geoms',[ls]):
            if g.length>0 and g.geom_type=='LineString':q=np.array(g.coords);ax.plot(q[:,0],q[:,1],color='#B9C0C8',lw=3.4 if c['n']!='PLASTER' else 2.2,zorder=5,solid_capstyle='butt')
    for g in blk:
        cx,cy=g.centroid.x,g.centroid.y
        for s_,co in((1,'#7B848E'),(.7,'#98A1AB'),(.38,'#B9C0C8')):patch(ax,af.scale(g,s_,s_,origin=(cx-2*(1-s_)*3,cy+2*(1-s_)*3)),fc=co,ec='none',zorder=6)
    patch(ax,sh,fc='none',ec='#15181C',lw=2.6,zorder=7);patch(ax,LAMP,fc='none',ec='#15181C',lw=2.4,zorder=7)
    # przekroj z gory
    bx=fig.add_axes([(ox+.2)/FW,(oy+.15)/FH,fw/FW,2.95/FH]);sw_=620.;bx.set_xlim(290,290+sw_);bx.set_ylim(-2152,-2152+sw_*2.95/fw) ;bx.axis('off')
    # obrocony uklad: os powietrza poziomo (y auta -> prawo), x auta -> gora
    ytop=0;f_=lambda P:np.stack([330+(np.asarray(P)[...,1]+2150)*1.45,-2150+(np.asarray(P)[...,0]-335)*.62],-1)
    zc=sh.representative_point().y if c['n'] not in('BUMERANG','SIERP') else 62
    ln=LineString([(-10,zc),(400,zc)]).intersection(sh);xs=[p for g in getattr(ln,'geoms',[ln]) for p in np.array(g.coords)[:,0]];Xl,Xr=min(xs),max(xs)
    a,b=world(Xl),world(Xr);p0,p1=np.array([529.,0]),np.array([595.,0]);yE=-1836.
    n_=np.array([-sin(radians(24)),cos(radians(24))])
    # beziery scianek
    def wall(P,xe):
        P=np.array(P);d=yE-40-P[1];q=[P,P+n_*d*.42,np.array([xe,yE-40-d*.45]),np.array([xe,yE-40])];t=T[:,None];w_=q[0]*(1-t)**3+q[1]*3*t*(1-t)**2+q[2]*3*t*t*(1-t)+q[3]*t**3;return np.vstack([w_,[[xe,yE]]])
    wl,wr=wall(a,529.),wall(b,595.);nn=len(wl);tt=np.r_[T,1.0]
    if c['th']<1:
        k=1-(1-c['th'])*np.exp(-((tt-.55)/.2)**2);m_=(wl+wr)/2;wl=m_+(wl-m_)*k[:,None];wr=m_+(wr-m_)*k[:,None]
    Ar=((np.sqrt(A)*(1-sm(tt))+np.sqrt(APIPE)*sm(tt))**2)*(1-(1-c['th'])*np.exp(-((tt-.55)/.2)**2))
    # panel
    lp_=c['lip']*.55
    for side,P in((-1,wl),(1,wr)):
        fx=FX[FX<P[0,0]-lp_] if side<0 else FX[FX>P[0,0]+lp_];fc_=np.stack([fx,np.interp(fx,FX,FY)],1)
        if len(fc_)==0:fc_=np.array([[P[0,0]+side*lp_,np.interp(P[0,0],FX,FY)]])
        e=fc_[-1] if side<0 else fc_[0];j=int(np.argmax(P[:,1]>P[0,1]+lp_*1.5));cc=np.array([P[0,0],P[0,1]]);t=np.linspace(0,1,14)[:,None];arc=e*(1-t)**2+cc*2*t*(1-t)+P[j]*t**2
        q=np.vstack([fc_,arc,P[j:]]) if side<0 else np.vstack([fc_[::-1],arc,P[j:]]);q=f_(q);bx.plot(q[:,0],q[:,1],color='#15181C',lw=4.2,solid_joinstyle='round',zorder=5)
        if side<0:Ql=(j,P)
    # strugi
    up=np.linspace(0,1,14)[:,None]
    for s_ in np.linspace(.07,.93,11):
        core=wl*(1-s_)+wr*s_
        if c['bulb']:
            m_=(wl+wr)/2;wd=np.linalg.norm(wr-wl,axis=1);bb=c['bulb']*np.sqrt(np.clip(1-((tt-.26)/.26)**2,0,1));off=(s_-.5)*2;sg=1 if off>=0 else -1
            core=m_+(wr-wl)/wd[:,None]*(sg*(bb+abs(off)*(wd/2-bb)))[:,None]
        st=core[0]-np.array([-.10,1])*95+np.array([(s_-.5)*46*(1 if A>40 else .6),0]);pre=st*(1-up)**2+(core[0]-n_*38)*2*up*(1-up)+core[0]*up**2
        q=np.vstack([pre[:-1],core]);vv=np.r_[np.linspace(.30,APIPE/A,13),APIPE/Ar];P2=f_(q);seg=np.stack([P2[:-1],P2[1:]],1)
        lc=LineCollection(seg,array=(vv[:-1]+vv[1:])/2,cmap=cm,norm=plt.Normalize(.3,1.15),linewidths=2.6,zorder=3,capstyle='round');bx.add_collection(lc)
    if c['bulb']:
        m_=(wl+wr)/2;wd=np.linalg.norm(wr-wl,axis=1);bb=c['bulb']*np.sqrt(np.clip(1-((tt-.26)/.26)**2,0,1));d_=(wr-wl)/wd[:,None];k=tt<=.5;
        q=f_(np.vstack([(m_-d_*bb[:,None])[k][::-1],(m_+d_*bb[:,None])[k]]));bx.fill(q[:,0],q[:,1],color='#7B848E',zorder=4)
    if c['v'] and not c['bulb']:
        nv=3 if c['n']=='SKRZELA' else (4 if c['n']=='KASKADA' else 7);k=slice(5,17) if c['n']!='PLASTER' else slice(5,11)
        for s_ in (np.arange(nv)+1)/(nv+1):q=f_((wl*(1-s_)+wr*s_)[k]);bx.plot(q[:,0],q[:,1],color='#15181C',lw=3,zorder=5)
    if c['n']=='SPLITTER':
        q=np.array([wl[0]+[-26,-9],wl[4]+[-22,4],wl[12]+[-34,0]]);q=f_(cat(q,False));bx.plot(q[:,0],q[:,1],color='#2F6FB3',lw=2.6,ls=(0,(3,2)),zorder=5)
    e=f_(np.array([(562,yE+14)]))[0];bx.text(e[0],e[1],'fi 70',fontsize=20,color='#15181C',va='center')
    rep.append((c['n'],round(A,1),round(marg,1),sh.is_valid))
print(*rep,sep='\n')
fig.savefig('Ksztalty tunelu 2D.png',dpi=100)
