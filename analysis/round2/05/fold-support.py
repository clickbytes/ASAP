"""Outcome-blind P-0133 fold geometry and plate crossover audit."""
import contextlib,io,json,runpy,sys,time
from pathlib import Path
import numpy as np
start=time.perf_counter();root=Path(__file__).resolve().parents[3];stage=sys.argv[1];sys.argv=['verify-multiplicity.py',stage]
with contextlib.redirect_stdout(io.StringIO()):m=runpy.run_path(str(root/'analysis/round2/02/verify-multiplicity.py'))
r=m['r'];assert len(r)==79572 and r.index.is_unique
block=r.block.to_numpy();cell=r.cell.to_numpy();plate=r.plate.to_numpy();group=r.group.to_numpy()
assert r.groupby('group').block.nunique().max()==1
assert np.array_equal(m['clean'].groupby('group').cell.transform('min').to_numpy(),m['clean'].block.to_numpy())
outside=cell!=block;folds=[];plate_flags=np.zeros(len(r),bool);cell_flags=np.zeros(len(r),bool)
for b in np.unique(block):
 test=block==b;train=~test;assert not set(group[test])&set(group[train]);assert not set(r.index[test])&set(r.index[train])
 sharedplates=np.intersect1d(plate[test],plate[train]);sharedcells=np.intersect1d(cell[test],cell[train]);tp=np.isin(plate[test],sharedplates);tc=np.isin(cell[test],sharedcells);plate_flags[test]=tp;cell_flags[test]=tc
 folds.append(dict(block=int(b),test_rows=int(test.sum()),test_rows_outside_assigned_cell=int(outside[test].sum()),training_rows_in_shared_actual_cells=int(np.isin(cell[train],sharedcells).sum()),shared_plates=len(sharedplates),test_rows_on_shared_plates=int(tp.sum()),test_fraction_on_shared_plates=float(tp.mean()),training_rows_on_shared_plates=int(np.isin(plate[train],sharedplates).sum()),test_rows_with_actual_cell_in_training=int(tc.sum()),test_fraction_actual_cell_in_training=float(tc.mean())))
groupcells=r.groupby('group').cell.nunique();retained_min=r.groupby('group').cell.transform('min').to_numpy()
print(json.dumps(dict(scope='metadata-only P-0133 spatial/plate crossover audit; no outcomes accessed',rows=len(r),blocks=len(folds),groups=int(r.group.nunique()),groups_spanning_multiple_retained_cells=int((groupcells>1).sum()),rows_outside_assigned_cell=int(outside.sum()),fraction_outside_assigned_cell=float(outside.mean()),rows_assigned_to_cell_below_retained_group_min=int((block!=retained_min).sum()),held_rows_on_train_shared_plates=int(plate_flags.sum()),held_fraction_on_train_shared_plates=float(plate_flags.mean()),held_rows_actual_cell_shared_with_training=int(cell_flags.sum()),held_fraction_actual_cell_shared_with_training=float(cell_flags.mean()),folds=folds,elapsed_seconds=time.perf_counter()-start),indent=2))
