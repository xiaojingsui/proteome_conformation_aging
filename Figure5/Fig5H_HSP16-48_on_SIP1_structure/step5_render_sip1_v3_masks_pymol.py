import json, os
from pymol import cmd
D=json.load(open('struct_sip1/structmap_sip1.json'))
cmd.reinitialize(); cmd.load('struct_sip1/SIP1_4YDZ_dimerAB_with_docked_Cterm_segments.pdb','m'); cmd.remove('hydro')
for k,v in (("ray_opaque_background",0),("orthoscopic",1),("surface_quality",1),("depth_cue",0),("fog",0),
            ("ray_trace_mode",0),("ambient",1.0),("direct",0.0),("reflect",0.0),("specular",0),("light_count",1),("antialias",0),("ray_shadows",0)): cmd.set(k,v)
cmd.bg_color("white"); cmd.hide('everything'); cmd.show('surface','m')
W,Hh=2400,1900
cmd.orient('m and chain A+B and resi 46-126'); cmd.zoom('m',buffer=2,complete=1); cmd.viewport(W,Hh)
FRONT=cmd.get_view(); cmd.turn('y',180); BACK=cmd.get_view()
out='struct_sip1/v3'; os.makedirs(out,exist_ok=True)
cmd.set_color('idbase',[0.2,0.2,0.2]); cmd.set_color('idseg',[1,0,1]); cmd.set_color('idpocket',[1,0,0])
# (1) which pixels belong to the docked segments (chains C, D) in the full view
cmd.color('idbase','m'); cmd.color('idseg','m and chain C+D')
for vn,v in (('front',FRONT),('back',BACK)):
    cmd.set_view(v); cmd.png(f"{out}/seg_{vn}.png",width=W,height=Hh,ray=1)
# (2) pocket footprint on the dimer alone (surface computed without the docked segments)
cmd.create('ab','m and chain A+B'); cmd.hide('everything'); cmd.show('surface','ab')
cmd.color('idbase','ab'); cmd.color('idpocket',"ab and resi "+"+".join(map(str,D['sites']['β4/β8 IXI pocket'])))
for vn,v in (('front',FRONT),('back',BACK)):
    cmd.set_view(v); cmd.png(f"{out}/pocketfull_{vn}.png",width=W,height=Hh,ray=1)
print(sorted(os.listdir(out)))
