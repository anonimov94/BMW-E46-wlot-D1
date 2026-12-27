# wyciaga skany z modelu glownego do dane\scan.blend
import bpy,sys
SRC,W=sys.argv[-2:]
bpy.ops.wm.read_homefile(use_empty=True)
N=['budabezlampy','ksztalt.001']
with bpy.data.libraries.load(SRC) as (a,b): b.objects=[n for n in N if n in a.objects];b.materials=['wlot.001']
for n in N:
    o=bpy.data.objects[n];bpy.context.scene.collection.objects.link(o);o.hide_viewport=False;o.hide_render=False;o.hide_set(False)
bpy.data.materials['wlot.001'].use_fake_user=True;bpy.context.view_layer.update()
bpy.ops.wm.save_as_mainfile(filepath=W+r"\scan.blend",compress=False);print('S GOTOWE')
