
import bpy,bmesh,sys,numpy as np
from math import cos,sin,radians,pi,atan2,degrees
from collections import Counter
from mathutils import Vector as V
from mathutils.bvhtree import BVHTree
W=sys.argv[-1]
bpy.ops.wm.open_mainfile(filepath=W+r"\D1_DYSZA.blend");dg=bpy.context.evaluated_depsgraph_get();col=bpy.data.collections['WLOT_OEM']
o1=bpy.data.objects['D1_DYSZA'];L=BVHTree.FromObject(o1,dg)
def bv(n):
    o=bpy.data.objects[n];m=o.data;m.calc_loop_triangles();a=np.empty(len(m.vertices)*3,np.float32);m.vertices.foreach_get('co',a);a=a.reshape(-1,3);M=np.array(o.matrix_world);a=a@M[:3,:3].T+M[:3,3];t=np.empty(len(m.loop_triangles)*3,np.int32);m.loop_triangles.foreach_get('vertices',t);return BVHTree.FromPolygons(a.tolist(),t.reshape(-1,3).tolist())
C=bv('budabezlampy');ph=radians(15.3);ex=V((cos(ph),sin(ph),0));ey=V((-sin(ph),cos(ph),0));ez=V((0,0,1))
sm=lambda x:(lambda x:x*x*(3-2*x))(min(1,max(0,x)))
class M:
    def __init__(s):s.v=[];s.f=[]
    def a(s,p):s.v.append(V(p));return len(s.v)-1
    def q(s,*i):
        i=[k for n_,k in enumerate(i) if k!=i[n_-1]]
        s.f.append(tuple(i))
def perim(i0,i1,j0,j1):
    return [(i,j0) for i in range(i0,i1)]+[(i1,j) for j in range(j0,j1)]+[(i,j1) for i in range(i1,i0,-1)]+[(i0,j) for j in range(j1,j0,-1)]
def br(m,a,b):
    n=len(a)
    for k in range(n):m.q(a[k],a[(k+1)%n],b[(k+1)%n],b[k])
def hole(pr,i0,i1,j0,j1,r,el,wx,wy):   # punkty otworu przypisane do obwodu komorki, lokalnie x,y
    ci,cj=(i0+i1)/2,(j0+j1)/2;R=[]
    for (i,j) in pr:
        x,y=(i-ci)*wx,(j-cj)*wy;a=atan2(y/((j1-j0)*wy),x/((i1-i0)*wx))
        R.append((r*cos(a),r*sin(a)+(el*max(-1,min(1,(y/((j1-j0)*wy/2))*1.0)) if el else 0)))
    if el: R=[(r*cos(a_:=atan2(y/((j1-j0)*wy),x/((i1-i0)*wx))),r*sin(a_)+(el if y>1e-9 else (-el if y<-1e-9 else 0))) for x,y in [((i-ci)*wx,(j-cj)*wy) for i,j in pr]]
    return R
def disc(m,ring,pr,i0,i1,j0,j1,pos):
    G={p:ring[k] for k,p in enumerate(pr)};P2={p:pos[k] for k,p in enumerate(pr)};ni,nj=i1-i0,j1-j0
    for i in range(i0+1,i1):
        for j in range(j0+1,j1):
            a,b=(i-i0)/ni,(j-j0)/nj
            p=(P2[(i,j0)]*(1-b)+P2[(i,j1)]*b+P2[(i0,j)]*(1-a)+P2[(i1,j)]*a)-(P2[(i0,j0)]*(1-a)*(1-b)+P2[(i1,j0)]*a*(1-b)+P2[(i0,j1)]*(1-a)*b+P2[(i1,j1)]*a*b)
            G[(i,j)]=m.a(p)
    for i in range(i0,i1):
        for j in range(j0,j1):m.q(G[(i,j)],G[(i+1,j)],G[(i+1,j+1)],G[(i,j+1)])
def slab(m,ni,nj,top,bot,cells):
    # cells: (i0,i1,j0,j1, fun(m,pr,topring,botring)) ; zamkniety plaster
    ins=lambda i,j:any(a<i<b and c<j<d for a,b,c,d,_,_ in cells)
    inb=lambda i,j,both:any(a<i<b and c<j<d and both_ for a,b,c,d,_,both_ in cells)
    T={(i,j):m.a(top(i,j)) for i in range(ni+1) for j in range(nj+1) if not ins(i,j)};Bt={(i,j):m.a(bot(i,j)) for i in range(ni+1) for j in range(nj+1) if not inb(i,j,1)}
    cin=lambda i,j,k:any(a<=i<b and c<=j<d and (k==0 or bo_) for a,b,c,d,_,bo_ in cells)
    for i in range(ni):
        for j in range(nj):
            if not cin(i,j,0):m.q(T[(i,j)],T[(i+1,j)],T[(i+1,j+1)],T[(i,j+1)])
            if not cin(i,j,1):m.q(Bt[(i,j)],Bt[(i,j+1)],Bt[(i+1,j+1)],Bt[(i+1,j)])
    pr=perim(0,ni,0,nj);br(m,[Bt[p] for p in pr],[T[p] for p in pr])
    for a,b,c,d,f,bo_ in cells:
        p=perim(a,b,c,d);f(m,p,[T[q] for q in p],[Bt[q] for q in p] if bo_ else None)
import json as _j;_c=_j.load(open(W+r'\parametry.json'))[0];RI,DEP=_c['wtopka_fi_mm']/2000,_c['wtopka_glebokosc_mm']/1000;WX=.002
def gniazdo(name,org,sgn,opp,extra):
    # org: punkt (i=8,j=0) na plaszczyznie styku; sgn: +1 otwory w dol (plaszczyzna na gorze), -1 otwory w gore
    m=M();top0=lambda i,j:org+ex*((i-8)*WX)-ey*(j*WX);nj=8+(1 if extra else 0)
    top=lambda i,j:top0(i,j) if j<=8 else extra(top0(i,8),0)
    def ins_(i0,i1):
        def f(m,p,tr,_):
            cc=org+ex*(((i0+i1)/2-8)*WX)-ey*(4*WX);prev=tr
            for r,dz in ((RI+.0004,0),(RI,.0006),(RI,DEP)):
                h=hole(p,i0,i1,0,8,r,0,WX,WX);P=[cc+ex*x-ey*y-ez*(dz*sgn) for x,y in h];q=[m.a(x) for x in P];br(m,prev,q);prev=q
            disc(m,prev,p,i0,i1,0,8,P)
        return f
    slab(m,16,nj,top,opp,[(0,8,0,8,ins_(0,8),0),(8,16,0,8,ins_(8,16),0)]);return m
def make(name,m,mat='wlot.001'):
    me=bpy.data.meshes.new(name);me.from_pydata([tuple(v) for v in m.v],[],m.f);bm=bmesh.new();bm.from_mesh(me);bmesh.ops.recalc_face_normals(bm,faces=bm.faces)
    if bm.calc_volume(signed=True)<0:bmesh.ops.reverse_faces(bm,faces=bm.faces)
    bm.to_mesh(me);bm.free();me.materials.append(bpy.data.materials[mat]);me.shade_smooth();me.set_sharp_from_angle(angle=radians(35));o=bpy.data.objects.new(name,me);col.objects.link(o);return o
def plane(c,x,y0,y1):
    P=[]
    for i in np.linspace(-x,x,13):
        for j in np.linspace(y0,y1,11):
            p=c+ex*float(i)+ey*float(j);h=C.ray_cast(V((p.x,p.y,.745)),-ez,.05)
            if h[0]:P.append((i,j,h[0].z))
    P=np.array(P);k=np.ones(len(P),bool)
    for _ in range(8):
        c_=np.linalg.lstsq(np.c_[np.ones(k.sum()),P[k,:2]],P[k,2],rcond=None)[0];k=np.abs(P[:,2]-np.c_[np.ones(len(P)),P[:,:2]]@c_)<.0008
    return c_
def wall(p):   # sciana lampy od tylu, z zakotwieniem 1.4 mm
    h=L.ray_cast(p+ey*.004,-ey,.12);assert h[0],tuple(p);return h[0]-ey*.0014
ALL=[];OFF=dict(A=.0245,B=.0235)
def ramie(tag,cx,cy,sh,zt):
    c=V((cx,cy,0));f=plane(c,.010,-.007,.007);zb=lambda x,y:f[0]+f[1]*x+f[2]*y+.0004
    ys=min(-((L.ray_cast(c+ex*(sh+float(x))+ez*zt-ey*.06,-ey,.12)[0]-c).dot(ey)) for x in np.linspace(-.016,.016,9))
    yr=-(ys-OFF[tag]);print('S',tag,'sciana %.1f mm od otworu pasa, tyl gniazda %.1f'%(ys*1000,-yr*1000))
    org=c+ex*sh+ey*yr+ez*zt
    def opp(i,j):
        d=j*WX if j<=8 else None
        if j<=8:return org+ex*((i-8)*WX)-ey*d-ez*(.0135+.45*d)
        p=org+ex*((i-8)*WX)-ey*.016-ez*(.0135+.45*.016);return wall(p)
    g=make('D1_gniazdo_'+tag,gniazdo('g',org,1,opp,lambda p,_:wall(p)))
    # ramie: rzedy j: 0..8 plytka na gniezdzie (od lampy do tylu), 8..8+K przejscie, potem 12 rzedow plytki pasa
    TK=.005;K=26;NJ=8+K+11;yp=[yr-.016+k*WX for k in range(9)];yt=-.012;yy=lambda j:yp[j] if j<=8 else (yp[8]+(yt-yp[8])*(j-8)/K if j<=8+K else yt+(j-8-K)*.002)
    def cen(i,j):
        y=yy(j);t=min(1,max(0,(y-yp[8])/(yt-yp[8])));s=sm(t);w=.016*(1-s)+.013*s;x=sh*(1-s)+w*(i-8)/8
        zc=(zt+.0001)*(1-s)+zb(x,y)*s if t<1 else zb(x,y)
        return x,y,zc,t
    def bot(i,j):
        x,y,z,t=cen(i,j);r=.008*sm(t/.22)*sm((.72-t)/.25)*(1 if abs(i-8)<=1 else 0);return c+ex*x+ey*y+ez*(z-r)
    def top(i,j):x,y,z,t=cen(i,j);return c+ex*x+ey*y+ez*(z+TK)
    def slot(i0,i1,j0,j1,r,el):
        def f_(m,p,tr,brg):
            X=[cen(*q) for q in p];xc=sum(cen(i,j)[0] for i in (i0,i1) for j in (j0,j1))/4;yc=(yy(j0)+yy(j1))/2;wx=abs(cen(i1,j0)[0]-cen(i0,j0)[0])/(i1-i0);wy=(yy(j1)-yy(j0))/(j1-j0)
            h=hole(p,i0,i1,j0,j1,r,el,wx,wy);zz=lambda x,y:zb(x,y) if j0>8 else zt+.0001
            A_=[m.a(c+ex*(xc+x)+ey*(yc+y)+ez*(zz(xc+x,yc+y)+TK)) for x,y in h];B_=[m.a(c+ex*(xc+x)+ey*(yc+y)+ez*zz(xc+x,yc+y)) for x,y in h]
            br(m,tr,A_);br(m,A_,B_);br(m,B_,brg)
        return f_
    m=M();slab(m,16,NJ,top,bot,[(0,8,0,8,slot(0,8,0,8,.0023,.0015),1),(8,16,0,8,slot(8,16,0,8,.0023,.0015),1),(0,16,8+K,NJ,slot(0,16,8+K,NJ,.0034,.0025),1)])
    r=make('D1_ramie_'+tag,m)
    for x in (-.008,.008):
        p=org+ex*x-ey*.008;h=C.ray_cast(p+ez*.006,ez,.3);hl=[L.ray_cast(p+ex*(.0042*cos(a))+ey*(.0042*sin(a))+ez*.0052,ez,.2)[0] is None for a in np.linspace(0,2*pi,24,False)];print('S  dostep od gory: auto',h[0] is None,'lampa: leb fi 8.4 wolny',all(hl))
    ALL.append((g,r))
ramie('A',.3965,-1.9415,0.0,.6925);ramie('B',.6165,-1.880,-.019,.6920)
# stopka dolna
c=V((.533,-1.925,0));zp=.6030;org=c+ey*(-.002)+ez*zp
def oppS(i,j):
    p=org+ex*((i-8)*WX)-ey*(j*WX);h=L.ray_cast(p,ez,.06);assert h[0];return h[0]+ez*.0014
g=make('D1_gniazdo_S',gniazdo('g',org,-1,oppS,None))
print('S stopka: grubosc materialu nad plaszczyzna mm',round(min((oppS(i,j).z-zp)*1000 for i in range(17) for j in range(9))-1.4,1))
zz=[C.ray_cast(V((q.x,q.y,.62)),-ez,.08) for q in [org+ex*float(x)-ey*float(y) for x in np.linspace(-.017,.017,20) for y in np.linspace(-.001,.017,12)]];zz=[h[0].z for h in zz if h[0]];zf=.5872;print('S stopka z',round(zf*1000,1),'wysokosc',round((zp-zf)*1000,1),'pokrycie',len(zz),'z 240')
pt=lambda i,j,z:c+ey*(-.002)+ex*((i-8)*WX)-ey*(j*WX)+ez*z
def step(i0,i1):
    def f(m,p,tr,brg):
        cc=c+ey*(-.002)+ex*(((i0+i1)/2-8)*WX)-ey*(4*WX);prev=tr
        for r,z in ((.0023,zp-.0001),(.0023,zp-.0052),(.0043,zp-.0052),(.0043,zf)):
            q=[m.a(cc+ex*x-ey*y+ez*z) for x,y in hole(p,i0,i1,0,8,r,0,WX,WX)];br(m,prev,q);prev=q
        br(m,prev,brg)
    return f
m=M();slab(m,16,8,lambda i,j:pt(i,j,zp-.0001),lambda i,j:pt(i,j,zf),[(0,8,0,8,step(0,8),1),(8,16,0,8,step(8,16),1)]);r=make('D1_stopka',m);ALL.append((g,r))
bpy.context.view_layer.update();dg=bpy.context.evaluated_depsgraph_get();T={}
for o in [x for p in ALL for x in p]:
    me=o.data;b=BVHTree.FromObject(o,dg);T[o.name]=b;F=[set(p.vertices) for p in me.polygons];E=Counter(k for p in me.polygons for k in p.edge_keys);ne=[x for x in b.overlap(b) if x[0]<x[1] and not F[x[0]]&F[x[1]]]
    U=V((cos(radians(40)),sin(radians(40)),0));u=[v.co.dot(U)*1000 for v in me.vertices]
    if ne:print('S   SI:',[tuple(round(q*1000) for q in me.polygons[x[0]].center) for x in ne][:4],[(len(F[x[0]]),round(me.polygons[x[0]].area*1e6,2)) for x in ne][:4])
    print('S',o.name,dict(Counter(map(len,F))),'zle krawedzie',sum(v!=2 for v in E.values()),'SI',len(ne),'kolizje auto',len(b.overlap(C)),'z lampa',len(b.overlap(L)),'u',round(min(u)),round(max(u)))
for g,r in ALL:print('S',g.name,'x',r.name,len(T[g.name].overlap(T[r.name])))
# otwory nie przebijaja do kanalu: odleglosc dna otworu od lampy
for o in [bpy.data.objects[n] for n in ('D1_gniazdo_A','D1_gniazdo_B','D1_gniazdo_S')]:
    o.name=o.name
gg=[p[0] for p in ALL]
bpy.context.view_layer.objects.active=gg[0]
bpy.data.objects.remove(bpy.data.objects['D1_DYSZA_mocowania'])
for o in [x for p in ALL for x in p]:o.parent=o1
bpy.ops.wm.save_as_mainfile(filepath=W+r"\D1_M4.blend")
sc=bpy.context.scene;cam=bpy.data.objects.new('CAM3',bpy.data.cameras.new('CAM3'));sc.collection.objects.link(cam);sc.camera=cam;cam.data.lens=85
sc.render.engine='BLENDER_WORKBENCH';S=sc.display.shading;S.light='STUDIO';S.show_cavity=True;S.cavity_type='BOTH';S.color_type='OBJECT';sc.render.resolution_x=1000;sc.render.resolution_y=620
for o in bpy.data.objects:o.color=(.55,.55,.58,1)
for g,r in ALL:g.color=(.95,.55,.15,1);r.color=(.25,.75,.35,1)
C_=bpy.data.objects['budabezlampy'];C_.color=(.45,.6,.8,1)
def shot(nm,d,vis,dist=1.35,T=V((.53,-1.95,.655))):
    for o in bpy.data.objects:
        if o.type=='MESH':o.hide_render=o not in vis
    v=V(d).normalized();cam.location=T+v*dist;cam.rotation_euler=(-v).to_track_quat('-Z','Y').to_euler();sc.render.filepath=W+"\\"+nm;bpy.ops.render.render(write_still=True)
al=[x for p in ALL for x in p]
shot('g1.png',(-.35,1,.75),[o1]+al);shot('g2.png',(-.35,1,.75),[o1]+gg);shot('g3.png',(.2,1,-.55),[o1]+gg);shot('g4.png',(.35,-1,1.1),[o1,C_]+al)
print('S GOTOWE')
