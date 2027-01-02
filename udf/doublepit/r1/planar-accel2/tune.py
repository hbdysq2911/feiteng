import json
def apply(sol,label,dd):
 ev=sol.scheme_eval.scheme_eval
 keys=['temperature','pressure','mom']
 def get():return [float(ev("(rpgetvar '"+k+"/relax)")) for k in keys]
 base=get()

 trials={'base':[.35,.6,.7],'energy':[.43,.6,.7],'both':[.43,.75,.82],'unit':[1.,1.,1.],'moderate':[.75,.8,.85],'temp':[.7,.6,.7],'flow':[.35,.9,.9],'full':[1.,.9,.9]}
 if label.startswith('b12'):label=label[3:]
 trials.update(jac=[.9,.75,.82],junit=[1.,1.,1.],jhalf=[.55,.9,.9],jbase=[.35,.6,.7],jstrict=[.9,.75,.82],jmid=[.65,.75,.82],jsafe=[.55,.6,.7],jlite=[.9,.75,.82],jmod=[.75,.75,.82])
 trials.update(tight=[.43,.75,.82],exact=[1.,1.,1.],robust=[.9,.9,.9],refined=base,refplus=[.35,.6,.7])
 vals=trials[label]
 assert base in ([.35,.6,.7],vals),base
 residuals=sol.settings.solution.monitor.residual.equations
 names=('continuity','x-velocity','y-velocity','energy')
 def current():return [float(residuals[k].absolute_criteria.get_state()) for k in names]
 print('ACTIVE EQUATIONS',residuals.get_object_names(),flush=True)
 oldres=current()
 target=[1.e-5,1.e-3,1.e-3,1.e-13]
 ref=target[:]
 if label in ('jmid','jsafe','jmod','jac','junit','jhalf','jstrict','tight','exact','robust','refined','refplus'):
  target=[1e-9,1e-8,1e-8,1e-13] if label not in ('refined','refplus','jstrict') else [1e-10,1e-9,1e-9,5e-14]
 assert any(all(abs(a-b)<1.e-10*b for a,b in zip(oldres,tr)) for tr in (ref,target)),oldres
 for nm,t,o in zip(names,target,oldres):
  if t!=o:residuals[nm].absolute_criteria.set_state(t)
 assert all(abs(a-b)<1.e-10*b for a,b in zip(current(),target))
 print('RESIDUALS',names,oldres,current(),flush=True)
 for k,q,old in zip(keys,vals,base):
  if q!=old:ev(f"(rpsetvar '{k}/relax {q})")
 assert get()==vals
 print('SETTINGS',label,keys,base,get(),flush=True)
 (dd/'test.json').write_text(json.dumps(dict(keys=keys,base=base,current=get(),label=label,res_ref=oldres,res=current())))
