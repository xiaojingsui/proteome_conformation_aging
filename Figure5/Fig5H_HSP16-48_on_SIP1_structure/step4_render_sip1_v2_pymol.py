import json, os
from pymol import cmd
D=json.load(open('struct_sip1/structmap_sip1.json'))
COL={'purple':'0x7B3294','cyan':'0x00AEEF'}; BASE='0xEEEEEE'
cmd.reinitialize(); cmd.load('struct_sip1/SIP1_4YDZ_dimerAB_with_docked_Cterm_segments.pdb','m'); cmd.remove('hydro')
def shaded():
    for k,v in (("ray_opaque_background",0),("orthoscopic",1),("ambient",0.55),("direct",0.45),("reflect",0.25),("specular",0),
                ("ray_shadows",0),("light_count",2),("surface_quality",1),("antialias",2),("depth_cue",0),("fog",0),
                ("ray_trace_mode",1),("ray_trace_color","grey30"),("ray_trace_gain",0.08)): cmd.set(k,v)
def flat():
    for k,v in (("ray_trace_mode",0),("ambient",1.0),("direct",0.0),("reflect",0.0),("specular",0),("light_count",1),("antialias",0),("ray_shadows",0)): cmd.set(k,v)
cmd.bg_color("white"); cmd.hide('everything'); cmd.show('surface','m'); shaded()
W,Hh=2400,1900
cmd.orient('m and chain A+B and resi 46-126'); cmd.zoom('m',buffer=2,complete=1); cmd.viewport(W,Hh)
FRONT=cmd.get_view(); cmd.turn('y',180); BACK=cmd.get_view()
out='struct_sip1/v2'; os.makedirs(out,exist_ok=True)
for tag in ('ts15','ts25'):
    cmd.color(BASE,'m')
    for r,c in D['colors'][tag].items(): cmd.color(COL[c],f"m and resi {r}")
    for vn,v in (('front',FRONT),('back',BACK)):
        cmd.set_view(v); cmd.png(f"{out}/{tag}_{vn}.png",width=W,height=Hh,ray=1)
# flat identity maps: one pure colour per site, no lighting, no antialiasing
flat()
cmd.set_color('idbase',[0.2,0.2,0.2]); cmd.set_color('idntr',[1,1,0]); cmd.set_color('idpocket',[1,0,0]); cmd.set_color('iddimer',[0,1,0]); cmd.set_color('idmotif',[0,0,1])
cmd.color('idbase','m'); cmd.color('idntr','m and resi 1-45')
for t,cname in (('β4/β8 IXI pocket','idpocket'),('β6+7 dimer interface','iddimer'),('C-term IXI motif','idmotif')):
    cmd.color(cname,"m and resi "+"+".join(map(str,D['sites'][t])))
for vn,v in (('front',FRONT),('back',BACK)):
    cmd.set_view(v); cmd.png(f"{out}/id_{vn}.png",width=W,height=Hh,ray=1)
print(sorted(os.listdir(out)))
