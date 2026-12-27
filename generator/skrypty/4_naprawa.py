
import bpy,bmesh,sys
from mathutils.bvhtree import BVHTree
W=sys.argv[-1]
bpy.ops.wm.read_homefile(use_empty=True)
def load(f):
    for o in list(bpy.data.objects):bpy.data.objects.remove(o)
    bpy.ops.wm.stl_import(filepath=f);o=bpy.context.scene.objects[0];bm=bmesh.new();bm.from_mesh(o.data);return o,bm
B=lambda bm:[e for e in bm.edges if not e.is_manifold]
def si(bm):
    bm.faces.ensure_lookup_table();t=BVHTree.FromBMesh(bm);F=[set(f.verts) for f in bm.faces];return sum(1 for a,b in t.overlap(t) if a<b and not F[a]&F[b])
for n in ('D1_czesc_A_grill','D1_czesc_B_rura'):
    f=W+'\\'+n+'.stl';o,bm=load(f);v0=bm.calc_volume()
    print('S',n,'start zle',len(B(bm)),[(len(e.link_faces),[round(c,2) for c in e.verts[0].co],round(e.calc_length(),3)) for e in B(bm)][:8])
    for it in range(12):
        b=B(bm)
        if not b:break
        # sklej bardzo bliskie, potem usun otoczenie i zaslep
        vs=list({v for e in b for v in e.verts})
        if it<3:bmesh.ops.remove_doubles(bm,verts=vs,dist=(.02,.05,.1)[it])
        b=B(bm)
        if not b:break
        fs=list({q for e in b for v in e.verts for q in v.link_faces})
        if it>=1:bmesh.ops.delete(bm,geom=fs,context='FACES')
        for v in [v for v in bm.verts if not v.link_faces]:bm.verts.remove(v)
        for e in [e for e in bm.edges if not e.link_faces]:bm.edges.remove(e)
        r=bmesh.ops.holes_fill(bm,edges=[e for e in bm.edges if e.is_boundary],sides=0)
        bmesh.ops.triangulate(bm,faces=[q for q in bm.faces if len(q.verts)>3])
        print('S  runda',it,'zle',len(B(bm)))
    bm.verts.ensure_lookup_table();bm.verts.index_update();seen=set();I=[]
    for v in bm.verts:
        if v.index in seen:continue
        st=[v];seen.add(v.index);G=[]
        while st:
            x=st.pop();G.append(x)
            for e in x.link_edges:
                y=e.other_vert(x)
                if y.index not in seen:seen.add(y.index);st.append(y)
        I.append(G)
    I.sort(key=len);
    for G in I[:-1]:
        fs={q for v in G for q in v.link_faces};c=[round(sum(v.co[i] for v in G)/len(G),1) for i in range(3)];vol=sum(q.verts[0].co.dot(q.verts[1].co.cross(q.verts[2].co)) for q in fs)/6;print('S  usuwam wyspe/pustka',len(G),'mm3 %.2f'%vol,c);bmesh.ops.delete(bm,geom=G,context='VERTS')
    bmesh.ops.recalc_face_normals(bm,faces=bm.faces)
    if bm.calc_volume(signed=True)<0:bmesh.ops.reverse_faces(bm,faces=bm.faces)
    bm.to_mesh(o.data);o.select_set(True);bpy.context.view_layer.objects.active=o;bpy.ops.wm.stl_export(filepath=f,export_selected_objects=True,global_scale=1.0)
    o,bm=load(f);print('S',n,'KONIEC zle',len(B(bm)),'trojkaty',len(bm.faces),'cm3 %.1f -> %.1f'%(v0/1000,bm.calc_volume()/1000),'samoprzeciecia',si(bm),[round(x) for x in o.dimensions])
