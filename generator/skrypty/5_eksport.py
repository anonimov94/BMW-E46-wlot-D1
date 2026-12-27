
import bpy,bmesh,sys
from math import radians
from mathutils import Matrix,Vector as V
W,Dd=sys.argv[-2:]
bpy.ops.wm.open_mainfile(filepath=W+r"\D1_M4.blend");R=Matrix.Rotation(radians(-15.3),4,'Z')
def out(me,n):
    for i in range(3):
        pass
    c=[v.co for v in me.vertices];lo=[min(p[i] for p in c) for i in range(3)];hi=[max(p[i] for p in c) for i in range(3)];me.transform(Matrix.Translation(V((-(lo[0]+hi[0])/2,-(lo[1]+hi[1])/2,-lo[2]))))
    o=bpy.data.objects.new('EX',me);bpy.context.scene.collection.objects.link(o);bpy.ops.object.select_all(action='DESELECT');o.select_set(True);bpy.context.view_layer.objects.active=o
    bpy.ops.wm.stl_export(filepath=Dd+'\\'+n+'.stl',export_selected_objects=True,global_scale=1.0);bpy.data.objects.remove(o)
    pre=set(bpy.data.objects);bpy.ops.wm.stl_import(filepath=Dd+'\\'+n+'.stl');o=(set(bpy.data.objects)-pre).pop();bm=bmesh.new();bm.from_mesh(o.data);print('S',n,'zle',sum(not e.is_manifold for e in bm.edges),[round(x,1) for x in o.dimensions],'cm3 %.1f'%(bm.calc_volume()/1000));bpy.data.objects.remove(o)
for n,rot in (('D1_ramie_A',Matrix.Rotation(radians(-90),4,'Y')),('D1_ramie_B',Matrix.Rotation(radians(-90),4,'Y')),('D1_stopka',Matrix.Rotation(radians(180),4,'X'))):
    me=bpy.data.objects[n].data.copy();me.transform(Matrix.Scale(1000,4)@rot@R);out(me,n)
for n in ('D1_czesc_A_grill','D1_czesc_B_rura'):
    pre=set(bpy.data.objects);bpy.ops.wm.stl_import(filepath=W+'\\'+n+'.stl');o=(set(bpy.data.objects)-pre).pop();me=o.data.copy();bpy.data.objects.remove(o);out(me,n)
