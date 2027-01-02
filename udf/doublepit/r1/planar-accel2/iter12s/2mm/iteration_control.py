import json
URF=[0.43, 0.75, 0.82]
CRITERIA=[1e-05, 0.001, 0.001, 1e-13]
KEYS=['temperature','pressure','mom']
NAMES=['continuity','x-velocity','y-velocity','energy']
def read(sol):
 ev=sol.scheme_eval.scheme_eval
 eq=sol.settings.solution.monitor.residual.equations
 return [float(ev("(rpgetvar '"+k+"/relax)")) for k in KEYS],[float(eq[k].absolute_criteria.get_state()) for k in NAMES]
def check(sol,i):
 URF=[.35,.6,.7] if i==100 else [.43,.75,.82]
 CRITERIA=[1e-9,1e-8,1e-8,1e-13] if i==100 else [1e-5,1e-3,1e-3,1e-13]
 vals,limits=read(sol)
 if vals!=URF or not all(abs(a-b)<1.e-10*b for a,b in zip(limits,CRITERIA)):
  raise RuntimeError("Iter12S relaxation or criteria changed. Check inputs and retry from accepted data.")
def apply(sol,ss,i):
 URF=[.35,.6,.7] if i==100 else [.43,.75,.82]
 CRITERIA=[1e-9,1e-8,1e-8,1e-13] if i==100 else [1e-5,1e-3,1e-3,1e-13]
 base,old=read(sol)
 if base not in ([.35,.6,.7],URF):raise RuntimeError("Unexpected initial relaxation")
 if not any(all(abs(a-b)<1.e-10*b for a,b in zip(old,t)) for t in ([1e-5,1e-3,1e-3,1e-13],[1e-9,1e-8,1e-8,1e-13])):
  raise RuntimeError("Unexpected initial criteria")
 eq=sol.settings.solution.monitor.residual.equations
 for nm,t,o in zip(NAMES,CRITERIA,old):
  if t!=o:eq[nm].absolute_criteria.set_state(t)
 for k,q,x in zip(KEYS,URF,base):
  if q!=x:sol.scheme_eval.scheme_eval(f"(rpsetvar '{k}/relax {q})")
 check(sol,i)
 (ss/('test_initial.json' if i==100 else 'test.json')).write_text(json.dumps(dict(keys=KEYS,base=base,current=URF,label="Iter12S",res_ref=old,res=CRITERIA)))
 print("ITER12 validated",URF,CRITERIA,flush=True)
