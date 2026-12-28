"""P0138 independent physical acceleration interpolation controls; synthetic only."""
import json,time,argparse
from pathlib import Path
import numpy as np
start=time.perf_counter();pa=argparse.ArgumentParser();pa.add_argument('--output',type=Path);args=pa.parse_args()
a=np.deg2rad([30,60,90,120,150]);test=np.linspace(a[0],a[-1],301);c=29979245800.;U=180/np.pi*3600*1e6;K=10*c/U
angular_nodes=-np.sin(a);velocity_nodes=-K*np.cos(a)
original_angular=np.interp(test,a,angular_nodes);original_velocity=np.interp(test,a,velocity_nodes)
new_angular=np.sin(test)*np.interp(np.cos(test),np.cos(a)[::-1],(angular_nodes/np.sin(a))[::-1]);new_velocity=np.interp(np.cos(test),np.cos(a)[::-1],velocity_nodes[::-1])
assert np.max(abs(new_angular+np.sin(test)))<1e-14 and np.max(abs(new_velocity+K*np.cos(test)))<1e-14
mid=(a[:-1]+a[1:])/2;half=np.diff(a)/2
analytic_a=np.sin(mid)*(1-np.cos(half));analytic_v=K*np.cos(mid)*(1-np.cos(half))
assert np.max(abs((np.interp(mid,a,angular_nodes)+np.sin(mid))-analytic_a))<1e-14
assert np.max(abs((np.interp(mid,a,velocity_nodes)+K*np.cos(mid))-analytic_v))<1e-14
assert np.max(abs(np.interp(np.cos(a),np.cos(a)[::-1],velocity_nodes[::-1])-velocity_nodes))<1e-14
z=np.array([.1,.3,.5,.7,1.]);monopoles=np.array([.2,-.4,.1,.8,-.2]);zz=np.linspace(.1,1,71)
# The velocity angle route preserves a z-interpolated angle-independent value.
for value in np.interp(zz,z,monopoles):assert np.max(abs(np.interp(np.cos(test),np.cos(a)[::-1],np.full(5,value))-value))<1e-14
out={'protocol':'P-0138','mask_scored':False,'synthetic_physical_axial_acceleration_q':1,'K_velocity_per_q':K,'angles_degrees':np.rad2deg(a).tolist(),'midpoint_degrees':np.rad2deg(mid).tolist(),'original_angular_signed_midpoint_error':analytic_a.tolist(),'original_velocity_signed_midpoint_error':analytic_v.tolist(),'preserving_angular_max_error':float(np.max(abs(new_angular+np.sin(test)))),'preserving_velocity_max_error':float(np.max(abs(new_velocity+K*np.cos(test)))),'node_identity':True,'cosine_coordinate_reversed':True,'velocity_monopole_preserved':True,'runtime_seconds':time.perf_counter()-start}
payload=json.dumps(out,indent=2)+'\n'
if args.output:args.output.write_text(payload)
print(payload)
