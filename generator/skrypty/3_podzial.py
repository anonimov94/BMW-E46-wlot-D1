
import bpy,bmesh,sys,numpy as np
from math import cos,sin,radians
from collections import Counter
from mathutils import Vector as V,Matrix
from mathutils.bvhtree import BVHTree
W=sys.argv[-1]
bpy.ops.wm.open_mainfile(filepath=W+r"\D1_M4.blend");sc=bpy.context.scene
U=V((cos(radians(40)),sin(radians(40)),0));D=V((-sin(radians(40)),cos(radians(40)),0));Zv=V((0,0,1))
pz=np.load(W+r"\poza.npz");z=np.load(W+r"\tyl.npz");BK=z['BK']@pz['R'].T+pz['t'];kE=int(z['kE']);K,n,_=BK.shape
dg=bpy.context.evaluated_depsgraph_get()
G0=V((.55,-1.95,.65));SC=1000.
wm=lambda c:c/SC+G0
def bad(bm):return sum(not e.is_manifold for e in bm.edges)
def isl(bm):
    bm.verts.ensure_lookup_table();bm.verts.index_update();p=list(range(len(bm.verts)))
    def f(a):
        while p[a]!=a:p[a]=p[p[a]];a=p[a]
        return a
    for e in bm.edges:p[f(e.verts[0].index)]=f(e.verts[1].index)
    return len({f(i) for i in range(len(p))})
def obj(name,vs,fs):
    m=bpy.data.meshes.new(name);m.from_pydata([tuple((V([float(q) for q in v])-G0)*SC) for v in vs],[],fs);bm=bmesh.new();bm.from_mesh(m);bmesh.ops.recalc_face_normals(bm,faces=bm.faces)
    if bm.calc_volume(signed=True)<0:bmesh.ops.reverse_faces(bm,faces=bm.faces)
    bm.to_mesh(m);bm.free();o=bpy.data.objects.new(name,m);sc.collection.objects.link(o);return o
def clean(bm):
    for d in (0,1e-5,1e-4,1e-3):
        if d:bmesh.ops.remove_doubles(bm,verts=bm.verts,dist=d);bmesh.ops.dissolve_degenerate(bm,edges=bm.edges,dist=d);bmesh.ops.triangulate(bm,faces=[f for f in bm.faces if len(f.verts)>3])
        for _ in range(6):
            fin=[f for f in bm.faces if any(len(e.link_faces)>2 for e in f.edges) and any(len(e.link_faces)==1 for e in f.edges)]
            if not fin:break
            bmesh.ops.delete(bm,geom=fin,context='FACES')
        lo=[e for e in bm.edges if not e.link_faces]
        if lo:bmesh.ops.delete(bm,geom=lo,context='EDGES')
        op=[e for e in bm.edges if e.is_boundary]
        if op and len(op)<12:bmesh.ops.triangulate(bm,faces=bmesh.ops.holes_fill(bm,edges=op,sides=0)['faces'])
        if not bad(bm):return
def bo(a,b,op,sv='EXACT'):
    x=a.modifiers.new('b','BOOLEAN');x.operation=op;x.object=b;x.solver=sv
    bpy.context.view_layer.update();me=bpy.data.meshes.new_from_object(a.evaluated_get(bpy.context.evaluated_depsgraph_get()));a.modifiers.clear();a.data=me
    bm=bmesh.new();bm.from_mesh(me);bmesh.ops.triangulate(bm,faces=bm.faces);clean(bm);bm.to_mesh(me);bm.free();return a
def copy(o,n):
    k=bpy.data.objects.new(n,o.data.copy());sc.collection.objects.link(k);return k
# wyspy czesci
parts=[]
for nm in ('D1_DYSZA','D1_gniazdo_A','D1_gniazdo_B','D1_gniazdo_S'):
    me=bpy.data.meshes.new_from_object(bpy.data.objects[nm].evaluated_get(dg));o=bpy.data.objects.new('t',me);sc.collection.objects.link(o)
    bm=bmesh.new();bm.from_mesh(me);bm.verts.ensure_lookup_table();seen=set()
    for v in bm.verts:
        if v.index in seen:continue
        st=[v];seen.add(v.index);G=[]
        while st:
            x=st.pop();G.append(x)
            for e in x.link_edges:
                y=e.other_vert(x)
                if y.index not in seen:seen.add(y.index);st.append(y)
        ix={x.index:i for i,x in enumerate(G)};F={f.index:f for x in G for f in x.link_faces}
        parts.append(obj('P',[x.co for x in G],[[ix[q.index] for q in f.verts] for f in F.values()]))
for p in parts:
    c=[wm(v.co).dot(U) for v in p.data.vertices];print('S element u mm',round(min(c)*1000),round(max(c)*1000),len(p.data.vertices))
parts.sort(key=lambda o:-len(o.data.vertices));full=parts[0]
for p in parts[1:]:bo(full,p,'UNION')
# pas zakladki za tylna scianka
def strip(d0,d1):
    bm=bmesh.new();vs=[bm.verts.new(p) for r in BK for p in r]
    for k in range(K-1):
        for q in range(n):bm.faces.new((vs[k*n+q],vs[k*n+(q+1)%n],vs[(k+1)*n+(q+1)%n],vs[(k+1)*n+q]))
    bm.normal_update();N=np.array([tuple(v.normal) for v in vs]).reshape(K,n,3);bm.free()
    fr=np.array([[tuple(v)] for v in BK[-3]]).reshape(n,3);
    # kierunek na zewnatrz rury
    if np.dot(N[-3,0],BK[-3,0]-BK[-3].mean(0))<0:N=-N
    a,b=8,K-5;A=BK[a:b]+N[a:b]*d0;B=BK[a:b]+N[a:b]*d1;m_=b-a;vs=list(A.reshape(-1,3))+list(B.reshape(-1,3));o=m_*n;fs=[]
    for k in range(m_-1):
        for q in range(n):
            q1=(q+1)%n;fs+= [(k*n+q,k*n+q1,(k+1)*n+q1,(k+1)*n+q),(o+k*n+q,o+(k+1)*n+q,o+(k+1)*n+q1,o+k*n+q1)]
    for q in range(n):
        q1=(q+1)%n;fs+=[(q,q1,o+q1,o+q)[::-1],((m_-1)*n+q,(m_-1)*n+q1,o+(m_-1)*n+q1,o+(m_-1)*n+q)]
    return obj('S',vs,fs)
def slab(u0,u1):
    P=[U*u+D*d+Zv*z_ for u in (u0,u1) for d in (-2.6,-1.4) for z_ in (.3,1.0)];return obj('C',P,[(0,1,3,2),(4,6,7,5),(0,4,5,1),(2,3,7,6),(0,2,6,4),(1,5,7,3)])
CUT=float(sys.argv[-2]);LA=.011;GAP=float(sys.argv[-3])
A=bo(copy(full,'D1_czesc_A_grill'),slab(-1.5,CUT),'INTERSECT');B=bo(copy(full,'D1_czesc_B_rura'),slab(CUT,0),'INTERSECT')
sa=bo(strip(-.0008,.0027),slab(CUT-LA,CUT-.0002),'INTERSECT','MANIFOLD');sb=bo(strip(GAP,.00262),slab(CUT-.0031,CUT+LA),'INTERSECT','MANIFOLD')
def info(o,t):
    bm=bmesh.new();bm.from_mesh(o.data);u=[wm(v.co).dot(U) for v in bm.verts];print('S',t,len(bm.faces),'zle',bad(bm),'vol cm3 %.2f'%(bm.calc_volume(signed=True)/1000),'u',(round(min(u)*1000,1),round(max(u)*1000,1)) if u else None);bm.free()
info(sa,'sa');info(sb,'sb');bo(A,sa,'UNION','MANIFOLD');info(A,'A+sa');bo(A,sb,'UNION','MANIFOLD');info(A,'A po')
CB=None;b=bpy.data.objects['budabezlampy'];CB=BVHTree.FromObject(b,dg);inv=b.matrix_world.inverted()
res=[]
for o in (A,B):
    bm=bmesh.new();bm.from_mesh(o.data)
    for _ in range(6):
        fin=[f for f in bm.faces if any(len(e.link_faces)>2 for e in f.edges) and any(len(e.link_faces)==1 for e in f.edges)]
        if not fin:break
        bmesh.ops.delete(bm,geom=fin,context='FACES')
    clean(bm);bm.verts.index_update();bm.to_mesh(o.data)
    v=np.array([tuple(q.co) for q in bm.verts]);best=None
    for a in range(0,180,2):
        c,s=cos(radians(a)),sin(radians(a));x=v[:,0]*c-v[:,1]*s;y=v[:,0]*s+v[:,1]*c;e=(max(np.ptp(x),np.ptp(y)),a,np.ptp(x),np.ptp(y));best=min(best,e) if best else e
    tt=BVHTree.FromPolygons([inv@q.co for q in bm.verts] if False else [(inv@wm(q.co)) for q in bm.verts],[[q.index for q in f.verts] for f in bm.faces])
    print('S',o.name,'trojkaty',len(bm.faces),'nieszczelne',bad(bm),'bryly',isl(bm),'cm3 %.0f'%(bm.calc_volume()/1000),'gabaryt mm %.0f x %.0f x %.0f (obrot %d)'%(best[2],best[3],np.ptp(v[:,2]),best[1]),'kolizje z nadwoziem',len(tt.overlap(CB)))
    res.append(best[1]);bm.free()
ta,tb=[BVHTree.FromPolygons([q.co for q in o.data.vertices],[p.vertices[:] for p in o.data.polygons]) for o in (A,B)]
print('S styk A/B par trojkatow',len(ta.overlap(tb)))
_i=bo(copy(A,'Pi'),B,'INTERSECT','MANIFOLD');bm=bmesh.new();bm.from_mesh(_i.data);print('S wspolna objetosc A i B mm3 %.1f'%(bm.calc_volume()));bm.free();bpy.data.objects.remove(_i)
_d=[]
for q in A.data.vertices:
    if wm(q.co).dot(U)>CUT+.001:
        h=tb.find_nearest(q.co);
        if h[0]:_d.append(h[3]*(1 if (q.co-h[0]).dot(h[1])>0 else -1))
print('S luz zakladki mm (min,5%,50%)',np.percentile(_d,[0,5,50]).round(2))
for o in list(sc.collection.objects):
    if o.name.split('.')[0] in ('t','P','S','C'):bpy.data.objects.remove(o)
for o in (A,B):
    bpy.ops.object.select_all(action='DESELECT');o.select_set(True);bpy.context.view_layer.objects.active=o
    bpy.ops.wm.stl_export(filepath=W+'\\'+o.name+'.stl',export_selected_objects=True,global_scale=1.0,apply_modifiers=True)
for o in (A,B):
    o.data.transform(Matrix.Translation(G0)@Matrix.Scale(1/SC,4));o.data.update()
bpy.data.libraries.write(W+r"\czesci.blend",{A,B})
np.save(W+r"\obrot.npy",np.array(res))
cam=bpy.data.objects.new('CAM2',bpy.data.cameras.new('CAM2'));sc.collection.objects.link(cam);sc.camera=cam;cam.data.lens=85
sc.render.engine='BLENDER_WORKBENCH';S=sc.display.shading;S.light='STUDIO';S.show_cavity=True;S.color_type='OBJECT';sc.render.resolution_x=1000;sc.render.resolution_y=560
A.color=(.9,.45,.12,1);B.color=(.25,.5,.8,1);B.location=U*.07
for o in bpy.data.objects:
    if o.type=='MESH':o.hide_render=o not in (A,B)
for nm,d in (('cz_f.png',(.1,-1,.2)),('cz_b.png',(-.35,1,.75))):
    v=V(d).normalized();cam.location=V((.55,-1.95,.655))+v*1.6;cam.rotation_euler=(-v).to_track_quat('-Z','Y').to_euler();sc.render.filepath=W+"\\"+nm;bpy.ops.render.render(write_still=True)
print('S GOTOWE')
