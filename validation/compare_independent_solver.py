#!/usr/bin/env python3
"""Check an additional pre-existing F1/F2 background implementation.

The independent historical compare_F1_F2_background.py formulation evolves
the same physical FLRW background in a regular (atanh x,atanh z,ln X) chart.
Compare against stored phase-portrait reference exit times.
"""
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"comparison"))
import compare_F1_F2_background as cmp

refs=json.loads((ROOT/"manuscript_figures"/"metadata"/"phase3D_visual_v2.json").read_text())
out={}
failed=[]
for model,param,horizon in [("F1",cmp.F1,205),("F2",cmp.F2,145)]:
    status,trace=cmp.run_case(param,horizon)
    expected=refs["models"][model]["orbits"][0]["N_exit"]
    observed=status["N_exit"]
    delta=abs(observed-expected) if observed is not None else None
    ok=(status["status"]=="COMPLETE_60" and observed is not None
        and delta<0.05 and status["D_min"]>0 and status["CH_min"]>0)
    out[model]={"status":status,"expected_exit":expected,
                "abs_exit_error":delta,"pass":ok}
    if not ok:failed.append(model)
    print(f"{model} second implementation: N_exit={observed}, expected={expected}, abs_diff={delta}, COMPLETE_60={status['status']=='COMPLETE_60'}, PASS={ok}",flush=True)
dest=ROOT/"validation"/"output"/"independent_implementation.json"
dest.parent.mkdir(exist_ok=True,parents=True)
dest.write_text(json.dumps({"scope":"independently coded homogeneous background with same physical model",
 "models":out,"pass":not failed},indent=2,allow_nan=False)+"\n")
if failed:raise SystemExit("FAIL secondary solver: "+",".join(failed))
print("PASS independent F1/F2 homogeneous background reimplementation")
