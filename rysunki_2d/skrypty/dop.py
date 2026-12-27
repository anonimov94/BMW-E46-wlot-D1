import re,numpy as np
src=open('plansza20.py',encoding='utf8').read();exec(src[:src.index("# --- koncepty")])
from scipy.sparse import diags,csr_matrix
from scipy.sparse.linalg import spsolve
from scipy.ndimage import gaussian_filter as G,zoom,distance_transform_edt as edt,map_coordinates
from scipy.spatial import cKDTree
from PIL import Image,ImageDraw
src2=src[src.index("# ---- geometria pomocnicza"):src.index("plt.rcParams")];exec(src2)
s_=.25;X0,X1,Z0,Z1=-6,430,-10,132;NX,NZ=int((X1-X0)/s_),int((Z1-Z0)/s_)
gx,gz=np.meshgrid(X0+(np.arange(NX)+.5)*s_,Z0+(np.arange(NZ)+.5)*s_)
def ras(P,ss=1):
    im=Image.new('L',(NX,NZ));ImageDraw.Draw(im).polygon([((x-X0)/s_,(z-Z0)/s_) for x,z in P],fill=255);return np.array(im)>0
def poly2(g):return np.array(g.exterior.coords)
mL=ras(poly2(LAMP));mI=ras(poly2(IND));dO=edt(mL)*s_
def harm(mM):
    k=3;a=mL[::k,::k];b=mM[::k,::k];fr=a&~b;id_=-np.ones(a.shape,int);id_[fr]=np.arange(fr.sum());n=fr.sum();I,J=np.nonzero(fr)
    rhs=np.zeros(n);r=[];c=[];
    for di,dj in((1,0),(-1,0),(0,1),(0,-1)):
        ii,jj=I+di,J+dj;q=id_[ii,jj];ok=q>=0;r.append(np.arange(n)[ok]);c.append(q[ok]);rhs+=b[ii,jj]
    r=np.concatenate(r);c=np.concatenate(c);M=diags([np.full(n,4.)],[0]).tocsr()-csr_matrix((np.ones(len(r)),(r,c)),(n,n))
    f=np.zeros(a.shape);f[b]=1;f[fr]=spsolve(M.tocsc(),rhs)
    yy,xx=np.mgrid[0:NZ,0:NX];return map_coordinates(f,[yy/k,xx/k],order=1,mode='nearest')
def crease(pts,amp,wa,wb,f0=.25,f1=.25):
    c=cat(pts,False,40);d=np.r_[0,np.cumsum(np.hypot(*np.diff(c,axis=0).T))];d/=d[-1];tr=cKDTree(c);D_,k=tr.query(np.stack([gx.ravel(),gz.ravel()],1),workers=-1);D_=D_.reshape(gx.shape);k=k.reshape(gx.shape)
    tn=np.gradient(c,axis=0);tn/=np.linalg.norm(tn,axis=1)[:,None]+1e-9;sd=(gx-c[k,0])*-tn[k,1]+(gz-c[k,1])*tn[k,0];sg=np.where(sd>=0,1,-1)*D_
    t=d[k];w=np.clip(t/max(f0,1e-6),0,1)*np.clip((1-t)/max(f1,1e-6),0,1);w=w*w*(3-2*w)
    return amp*w*np.where(sg>0,np.exp(-(D_/wa)**2),np.exp(-(D_/wb)**2))
def section(M,t,c):
    e=sm(t);q=M+(EXIT-M)*e
    if c.get('th',1)<1:m=q.mean(0);q=m+(q-m)*(1-(1-c['th'])*np.exp(-((t-.33)/.17)**2))
    return q
def render(c):
    sh=c['sh'];M=rs(sh,480);E2=np.array([(340+25.3*cos(a),64+33*sin(a)) for a in np.linspace(0,2*pi,480,False)]);globals()['EXIT']=E2
    mM=ras(poly2(sh));ph=harm(mM);dm=edt(~mM)*s_;R=c['lip']
    di=np.clip((c.get('xr',300)-gx)/c.get('xw',190),0,1);di=di*di*(3-2*di)
    dep=c['D']*(ph**c.get('pw',1.6))*(.22+.78*di)
    x=np.clip(1-dm/R,0,1-1e-6);dep+=R*.95*(1-(1-x**2.4)**(1/2.4))
    fade=np.clip(dO/14,0,1);fade=fade*fade*(3-2*fade)
    for q in c['cr']:dep+=crease(*q)*fade
    dep+=np.where(dO<5,(5-dO)**2*.09,0)
    dep=G(dep,3.0);dep+=.0011*(gz-62)**2+.00022*(gx-150)**2*.5
    # wnetrze
    K_=170;t_=np.zeros(gx.shape);mk=mM.copy()
    for k in range(1,K_+1):mk&=ras(section(M,k/K_,c));t_[mk]=k/K_
    w=G(mM.astype(float),5)+1e-6;ti=G(np.where(mM,t_,0),5)/w;ti=np.where(mM,ti,0)
    # normalne
    gy_,gx_=np.gradient(-dep,s_);n=np.stack([-gx_,-gy_,np.ones_like(gx_)],-1)
    ty,tx=np.gradient(ti*150,s_);ni=np.stack([tx,ty,np.full_like(tx,.55)],-1)
    lipin=np.exp(-(edt(mM)*s_)/3.2)[...,None]
    n=np.where(mM[...,None],ni,n);n/=np.linalg.norm(n,axis=-1,keepdims=True)
    def light(n):
        l=np.array([-.38,.72,.58]);l/=np.linalg.norm(l);df=np.clip((n*l).sum(-1),0,1);r=2*n[...,2:3]*n-np.array([0,0,1.])
        sky=1/(1+np.exp(-(r[...,1]-.05)/.10));bar=np.exp(-((r[...,1]-.52)/.13)**2);b2=np.exp(-((r[...,0]+.55)/.16)**2)*np.clip(r[...,1]+.4,0,1);rim=np.exp(-((r[...,1]+.62)/.10)**2)
        return df,sky,bar,b2,rim
    df,sky,bar,b2,rim=light(n);base=np.array(c.get('col',(.40,.42,.45)))
    I=base*(.30+1.05*df)[...,None]+(.05*sky+.30*bar+.12*b2+.05*rim)[...,None]*np.array([.96,.98,1.])
    ao=np.where(mM,np.exp(-3.4*ti)*.62,1-.36*np.exp(-dm/5));I*=ao[...,None]
    # kierunkowskaz
    u=(gz-10)/110;oc=np.stack([.90-.10*np.abs(u-.62),.86-.12*np.abs(u-.62),.80-.14*np.abs(u-.62)],-1)+(.20*np.exp(-((u-.80+.0006*(gx-330))/.05)**2)+0*gx)[...,None]
    dI=edt(mI)*s_;oc=np.clip(oc-np.exp(-dI/2.0)[...,None]*.35,0,1)
    A1=G(mL.astype(float),1.0)[...,None];A2=G(mI.astype(float),1.0)[...,None];I=np.clip(I,0,1)
    I=I/(1) ;out=np.ones(I.shape)*np.array([1,1,1.]);out=out*(1-A2)+oc*A2;out=out*(1-A1)+I*A1
    return np.clip(out,0,1)**.86
# --------- dopracowane
arcs=lambda *a:list(a)
drop=[(96,79),(140,86),(190,97),(240,105),(286,103),(316,82),(316,50),(292,26),(254,19),(214,27),(178,49),(138,69)]
D=[]
def add(k,n,o,o2,sh,**kw):
    if not isinstance(sh,Polygon):sh=Polygon(cat(sh)).buffer(0)
    sh=sh.intersection(LAMP.buffer(-11,quad_segs=24)).buffer(-2.2,quad_segs=24).buffer(2.2,quad_segs=24).buffer(5).buffer(-5);sh=max(getattr(sh,'geoms',[sh]),key=lambda g:g.area)
    D.append(dict(k=k,n=n,o=o,o2=o2,sh=sh,cr=kw.pop('cr',[]),**kw))
slit=[(40,62),(66,81),(110,94),(170,101),(235,105),(290,104),(317,84),(317,56),(296,34),(270,33),(248,49),(214,66),(160,71),(96,66)]
add('SZCZELINA','KATANA','Biegnie równo z górną linią lampy,','przy kole opada i otwiera się jak ostrze',slit,D=13,lip=11,cr=[([(22,44),(80,49),(150,53),(206,46),(244,24)],5.5,5,17)],xr=330,xw=300)
ven=[(136,52),(152,90),(196,101),(250,105),(300,103),(318,84),(317,46),(298,24),(256,19),(204,24),(160,31)]
fl=[([(16+7*k,30+22*k),(70,38+17*k),(120,45+13*k),(178,50+10*k)],5.5,8.2-.5*k,8.2-.5*k,.85,.08) for k in range(3)]
add('VENTURI','DYSZA','Trzy szerokie bruzdy zbiegają się do wlotu,','w głębi widać przewężenie dyszy',ven,D=19,lip=15,th=.80,cr=fl)
add('KROPLA','ŁZA','Asymetryczna kropla z uniesionym ogonem,','jedna linia prowadzi ją od czubka lampy',drop,D=17,lip=15,cr=[([(10,30),(50,58),(96,76),(150,83)],5.5,4,16,.35,.2),([(34,24),(90,34),(150,40),(200,30)],3.5,4,14)])
egg=[(196,66),(206,92),(238,106),(280,103),(310,84),(316,56),(300,28),(266,18),(230,24),(204,42)]
add('LEJ','NAUTILUS','Jajowata trąbka z szeroką, miękką krawędzią,','spiralna linia zawija się dookoła otworu',egg,D=20,lip=19,cr=[([(14,34),(60,66),(116,93),(176,107),(214,109)],6,4.5,19,.3,.25),([(330,82),(326,44),(300,17),(250,11),(200,22),(168,50),(120,62),(70,48)],5,4.5,15,.15,.5)])
tb=[]
for t in np.linspace(0,1,200):
    b_=np.array([(212,103),(176,92),(158,66),(168,40),(206,21)]);tb.append(t)
bz=cat([(212,103),(178,93),(160,66),(170,40),(208,20)],False,50);tn_=np.gradient(bz,axis=0);tn_/=np.linalg.norm(tn_,axis=1)[:,None];tq=np.linspace(0,1,len(bz))
tb=[tuple(p+np.array([-q[1],q[0]])*(-4.6*np.cos(2*pi*3*t-pi)*np.sin(pi*t)**.8)) for p,q,t in zip(bz,tn_,tq)]
wh=Polygon(tb+list(cat([(210,20),(262,18),(300,28),(319,60),(300,101),(250,105),(204,103)],False)))
wf=[([(24+8*k,38+17*k),(80,46+15.5*k),(130,47+17*k),(176,45+18*k)],-4.2,9.5,9.5,.85,.04) for k in range(3)]
add('WIELORYB','HUMBAK','Falowana krawędź tylko od strony napływu,','grzbiety wygasają miękko na panelu',wh,D=19,lip=12,cr=wf)
hi=[(104,82),(126,98),(190,103),(250,107),(298,104),(319,84),(308,64),(270,57),(210,59),(150,68)]
add('PODCIĘCIE','PÓŁKA','Wysoki wlot, pod nim głębokie podcięcie,','ostra półka rozdziela górę i dół',hi,D=12,lip=11,cr=[([(18,28),(80,46),(150,45),(226,35),(300,36)],13,9,15,.35,.30)],xr=330,xw=260)
dt=[]
C1=cat([(100,78),(134,68),(168,54),(196,36),(226,22),(262,18)],False)
for j,p in enumerate(C1):
    t=j/len(C1);dt.append((p[0]+3.8*np.sin(2*pi*3*t)*np.sin(pi*t)**.7*.55,p[1]+3.8*np.sin(2*pi*3*t)*np.sin(pi*t)**.7*.9))
dw=Polygon(dt+list(cat([(262,18),(298,28),(319,60),(302,98),(250,106),(194,99),(140,87),(100,78)],False)))
add('KROPLA + WIELORYB','ŁZA HUMBAKA','Kropla z falą tylko na dolnej krawędzi,','bruzdy schodzą w stronę dolnych łuków',dw,D=17,lip=12,cr=[([(10,30),(50,58),(98,76),(150,83)],5,4,15,.35,.2)]+[([(24+36*k,26+1*k),(84+32*k,40-4*k),(136+30*k,63-13*k)],3.4,8.5,8.5,.9,.05) for k in range(3)])
sv=[(74,66),(98,85),(150,96),(210,101),(264,105),(302,102),(319,80),(314,48),(294,28),(262,28),(222,42),(160,54),(100,57)]
add('SZCZELINA + VENTURI','ODRZUT','Długi wlot rozszerza się ku rurze,','dwie linie zbiegają się w jego czubku',sv,D=15,lip=12,th=.84,cr=[([(16,32),(44,52),(82,64)],5,4,13,.4,.1),([(44,97),(66,88),(100,82)],-4.5,4,12,.4,.1),([(60,30),(130,38),(196,32)],4,4.5,13)],xr=330,xw=280)
eg2=[(176,76),(196,97),(236,106),(284,104),(316,84),(316,58),(292,42),(250,38),(206,48)]
add('LEJ + PODCIĘCIE','SKRZYDŁO','Miękka trąbka zawieszona nad podcięciem,','dolna warga działa wizualnie jak skrzydło',eg2,D=17,lip=16,cr=[([(14,30),(76,52),(140,50),(200,30),(260,20),(326,28)],11,6,13,.35,.12),([(28,70),(90,96),(160,106)],4,4,16)],xr=325,xw=230)
if __name__=='__main__':
    plt.rcParams['font.family']='DejaVu Sans';CW,CH=11.4,8.2;FW,FH=3*CW+.8,3*CH+2.6
    fig=plt.figure(figsize=(FW,FH),dpi=100,facecolor='#EEF0F2')
    fig.text(.6/FW,1-.9/FH,'Dopracowane wloty, BMW E46, lewy reflektor',fontsize=44,weight='bold',color='#15181C',va='center')
    fig.text(.6/FW,1-1.75/FH,'Rysunek 2D na obrysie lampy ze skanu, cieniowany podgląd kształtu. 1–6: Twoje archetypy, 7–9: ich połączenia.',fontsize=24,color='#4A525B',va='center')
    for i,c in enumerate(D):
        ox=.4+(i%3)*CW;oy=FH-2.5-(i//3+1)*CH+.2;w,h=CW-.4,CH-.4
        bg=fig.add_axes([ox/FW,oy/FH,w/FW,h/FH]);bg.set_facecolor('white');bg.set_xticks([]);bg.set_yticks([]);[q.set_color('#D3D8DD') for q in bg.spines.values()]
        sh=c['sh'];A=sh.area*1.07/100
        fig.text((ox+.35)/FW,(oy+h-.75)/FH,str(i+1),fontsize=46,weight='bold',color='#E2542B',va='center')
        fig.text((ox+1.35)/FW,(oy+h-.55)/FH,c['n'],fontsize=33,weight='bold',color='#15181C',va='center')
        fig.text((ox+1.35)/FW,(oy+h-1.1)/FH,'z archetypu '+c['k'] if '+' not in c['k'] else c['k'],fontsize=19,color='#4A525B',va='center')
        fig.text((ox+w-.35)/FW,(oy+h-.55)/FH,'%.0f cm²'%A,fontsize=27,weight='bold',color='#15181C',va='center',ha='right');fig.text((ox+w-.35)/FW,(oy+h-1.1)/FH,'%.1f × przekrój rury'%(A/APIPE),fontsize=19,color='#4A525B',va='center',ha='right')
        fw=w-.5;fh=fw*(Z1-Z0)/(X1-X0);ax=fig.add_axes([(ox+.25)/FW,(oy+h-1.45-fh)/FH,fw/FW,fh/FH]);ax.imshow(render(c),origin='lower',extent=(X0,X1,Z0,Z1),interpolation='lanczos',aspect='auto');ax.set_xlim(X0,X1);ax.set_ylim(Z0,Z1);ax.axis('off')
        # rysunek techniczny: linie
        fh2=2.75;bx=fig.add_axes([(ox+.25)/FW,(oy+.2)/FH,(fw*.56)/FW,fh2/FH]);bx.set_xlim(-8,356);bx.set_ylim(-14,-14+364*fh2/(fw*.56));bx.axis('off')
        patch(bx,LAMP,fc='#F6F7F8',ec='#15181C',lw=2);M=rs(sh,480);E2=EXIT
        mp=patch(bx,sh,fc='#DDE2E7',ec='none')
        for t in np.linspace(0,1,9)[1:]:
            pa=PathPatch(pp(section(M,t,c)),fc='none',ec='#7B858F',lw=1.1);bx.add_patch(pa);pa.set_clip_path(mp)
        for q in c['cr']:
            z=cat(q[0],False);bx.plot(z[:,0],z[:,1],color='#2F6FB3',lw=1.8,ls=(0,(5,2)))
        patch(bx,sh,fc='none',ec='#E2542B',lw=3)
        fig.text((ox+.25+fw*.59)/FW,(oy+2.15)/FH,c['o']+'\n'+c['o2'],fontsize=17.5,color='#15181C',va='top',linespacing=1.5,wrap=False) if 0 else None
        import textwrap
        fig.text((ox+.25+fw*.585)/FW,(oy+2.55)/FH,'\n'.join(textwrap.wrap(c['o']+' '+c['o2'],27)),fontsize=19,color='#15181C',va='top',linespacing=1.45)
        print(c['n'],round(A,1),round(A/APIPE,2),'odstep',round(LAMP.exterior.distance(sh),1),sh.geom_type)
    fig.savefig('Dopracowane wloty 2D.png',dpi=100)
