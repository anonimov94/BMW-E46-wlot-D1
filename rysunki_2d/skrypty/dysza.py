src0=open('dop.py',encoding='utf8').read();exec(src0[:src0.index("# --------- dopracowane")])
import textwrap
def mouth(xL,xR=319,zT=104.5,zB=17,sl=0,tp=.25,e=3.4,til=.035):
    cx,a=(xL+xR)/2,(xR-xL)/2;cz,b=(zT+zB)/2,(zT-zB)/2;P=[]
    for f in np.linspace(0,2*pi,400,False):
        c_,s1=cos(f),sin(f);x=cx+a*np.sign(c_)*abs(c_)**(2/e);z=b*np.sign(s1)*abs(s1)**(2/e)
        k=(x-xL)/(xR-xL);z*=1-tp*(1-k)**1.5;zz=cz+z+tp*6*(1-k)+til*(x-cx);x+=sl*(zz-cz)*(1-k)**1.1;P.append((x,zz))
    return Polygon(P).buffer(0)
def grooves(sh,n,amp,w,x0=20,sp0=20,z0=52,f0=.85,cz=None):
    b=sh.bounds;R=[];h=[]
    for k in range(n):
        u=(k-(n-1)/2)
        # cel na lewej krawedzi otworu
        xs=b[0]+.30*(b[2]-b[0])*0+16
        ln=LineString([(xs,-50),(xs,200)]).intersection(sh);zl,zh=ln.bounds[1],ln.bounds[3];zt=(zl+zh)/2+u*(zh-zl)/(n+.25)
        ln2=LineString([(-20,zt),(400,zt)]).intersection(sh);xe=ln2.bounds[0]+14
        zs=z0+u*sp0;xs_=x0+max(0,zs-20)*.48;R.append(([(xs_,zs),(xs_+(xe-xs_)*.36,zs+(zt-zs)*.45),(xs_+(xe-xs_)*.7,zs+(zt-zs)*.88),(xe,zt)],amp,w,w,f0,.05))
    return R
V=[]
def add(n,ch,m,g,th=.80,R=15,D=18):
    sh=mouth(**m);cl=sh.intersection(LAMP.buffer(-9,quad_segs=24)).buffer(-6).buffer(6).buffer(12).buffer(-12)
    cl=max(getattr(cl,'geoms',[cl]),key=lambda q:q.area)
    V.append(dict(n=n,ch=ch,sh=cl,cr=grooves(cl,**g),g=g,th=th,lip=R,D=D))
B_=dict(xL=140,tp=.36);G_=dict(n=3,amp=5.5,w=8)
add('BAZA','Punkt wyjścia: DYSZA z równą dolną krawędzią',B_,G_)
add('DŁUGA','Otwór dłuższy o 4 cm, bruzdy krótsze',dict(B_,xL=98,tp=.50),dict(G_,sp0=16),D=16)
add('KRÓTKA','Zwarty otwór, długi rozbieg bruzd',dict(B_,xL=184,tp=.18),dict(G_,amp=6.5,w=9),R=18,D=21)
add('SKOS','Przednia krawędź równoległa do skosu lampy',dict(B_,xL=150,tp=.22,sl=.55),dict(G_,w=8))
add('NISKA','Otwór niższy o 3 cm, wygląda na szerszy',dict(B_,xL=120,zT=94,zB=36,tp=.32),dict(G_,sp0=17,w=7,amp=5),D=16)
add('PIĘĆ BRUZD','Więcej drobnych linii, wygląd dyfuzora',B_,dict(n=5,amp=4.6,w=5.2,sp0=13.5))
add('JEDEN KANAŁ','Jedna szeroka, głęboka rynna zamiast bruzd',B_,dict(n=1,amp=15,w=21,z0=50),D=15)
add('MOCNE GARDŁO','Najgłębsze przewężenie i największy promień',dict(B_,xL=136,tp=.30),dict(G_,amp=5),th=.66,R=21,D=20)
add('STRZAŁA','Otwór zwęża się w klin, bruzdy zbiegają się w czubku',dict(B_,xL=104,tp=.74,e=2.7,sl=.25),dict(n=3,amp=6,w=7.5,sp0=22))
def area(P):x,y=P.T;return abs(np.sum(x*np.roll(y,-1)-y*np.roll(x,-1)))/2*1.07/100
plt.rcParams['font.family']='DejaVu Sans';CW,CH=11.4,8.5;FW,FH=3*CW+.8,3*CH+2.6
fig=plt.figure(figsize=(FW,FH),dpi=100,facecolor='#EEF0F2')
fig.text(.6/FW,1-.9/FH,'DYSZA: 9 wariacji parametrów',fontsize=44,weight='bold',color='#15181C',va='center')
fig.text(.6/FW,1-1.75/FH,'Rysunek 2D na obrysie lampy ze skanu. Na pomarańczowo parametry zmienione względem wersji 1.',fontsize=24,color='#4A525B',va='center')
base=None
for i,c in enumerate(V):
    ox=.4+(i%3)*CW;oy=FH-2.5-(i//3+1)*CH+.2;w,h=CW-.4,CH-.4
    bg=fig.add_axes([ox/FW,oy/FH,w/FW,h/FH]);bg.set_facecolor('white');bg.set_xticks([]);bg.set_yticks([]);[q.set_color('#D3D8DD') for q in bg.spines.values()]
    sh=c['sh'];b=sh.bounds;A=sh.area*1.07/100;M=rs(sh,480);E2=np.array([(340+25.3*cos(a),64+33*sin(a)) for a in np.linspace(0,2*pi,480,False)]);EXIT=E2
    # pole wzdluz tunelu (kolo rury = 34.2)
    ag=[]
    for t in np.linspace(0,1,60):
        e=sm(t);k=1-(1-c['th'])*exp(-((t-.33)/.17)**2);ag.append(((sqrt(A)*(1-e)+sqrt(APIPE)*e)*k)**2)
    gmin=min(ag)
    fig.text((ox+.35)/FW,(oy+h-.75)/FH,str(i+1),fontsize=46,weight='bold',color='#E2542B',va='center')
    fig.text((ox+1.35)/FW,(oy+h-.55)/FH,c['n'],fontsize=33,weight='bold',color='#15181C',va='center')
    fig.text((ox+1.35)/FW,(oy+h-1.12)/FH,c['ch'],fontsize=19.5,color='#4A525B',va='center')
    fw=w-.5;fh=fw*(Z1-Z0)/(X1-X0);ax=fig.add_axes([(ox+.25)/FW,(oy+h-1.5-fh)/FH,fw/FW,fh/FH]);ax.imshow(render(c),origin='lower',extent=(X0,X1,Z0,Z1),interpolation='lanczos',aspect='auto');ax.axis('off')
    fh2=2.75;bx=fig.add_axes([(ox+.25)/FW,(oy+.2)/FH,(fw*.54)/FW,fh2/FH]);bx.set_xlim(-8,356);bx.set_ylim(-14,-14+364*fh2/(fw*.54));bx.axis('off')
    patch(bx,LAMP,fc='#F6F7F8',ec='#15181C',lw=2);mp=patch(bx,sh,fc='#DDE2E7',ec='none')
    for t in np.linspace(0,1,9)[1:]:
        pa=PathPatch(pp(section(M,t,c)),fc='none',ec='#7B858F',lw=1.1);bx.add_patch(pa);pa.set_clip_path(mp)
    for q in c['cr']:z=cat(q[0],False);bx.plot(z[:,0],z[:,1],color='#2F6FB3',lw=1.9,ls=(0,(5,2)))
    patch(bx,sh,fc='none',ec='#E2542B',lw=3)
    pr=[('otwór','%.0f × %.0f mm'%((b[2]-b[0])*1.07,b[3]-b[1])),('pole','%.0f cm²'%A),('bruzdy','%d × %.0f mm'%(c['g']['n'],c['g']['amp'])),('gardło','%.0f%%'%(100*c['th'])),('promień krawędzi','%.0f mm'%c['lip'])]
    base=base or dict(pr)
    for k,(a_,v_) in enumerate(pr):
        y=(oy+2.72-k*.52)/FH;fig.text((ox+.25+fw*.575)/FW,y,a_,fontsize=18.5,color='#4A525B',va='center');chg=v_!=base[a_]
        fig.text((ox+w-.3)/FW,y,v_,fontsize=20,weight='bold',color='#C8431C' if chg else '#15181C',va='center',ha='right')
    print(c['n'],pr,'min przekroj cm2 %.1f'%gmin,'odstep %.1f'%LAMP.exterior.distance(sh))
fig.savefig('Dysza wariacje 2D.png',dpi=100)
