"""Create native postprocessing objects using the active solver's allowed variable names."""
from pathlib import Path
import traceback,json
def configure(s,d,probe=False):
 dest=Path(d)/'display.log'
 def log(*a):
  with dest.open('a',encoding='utf8') as f:print(*a,file=f)
 def group(o,k):
  if k not in o.get_object_names():o.create(name=k)
  return o[k]
 try:
  a=s.settings;g=a.results.graphics
  pl=group(a.results.surfaces.plane_surface,'dp-mid')
  methods=pl.method.allowed_values();log('methods',methods)
  val=next(x for x in methods if 'xy' in x.lower())
  pl.method.set_state(val);pl.z.set_state(0.)
  log('plane',pl.get_state())
  for var,name in [('vof','dp-vapor'),('temp','dp-temperature')]:
   o=group(g.contour,name)
   fields=o.field.allowed_values()
   log('fields',[x for x in fields if any(k in x.lower() for k in ('phase-2','temperature','volume-fraction','vof'))][:45])
   if var=='vof':
    field=next(x for x in fields if 'phase-2' in x and ('vof' in x or 'volume-fraction' in x))
   else:field=next(x for x in ('temperature','static-temperature','mixture-temperature') if x in fields)
   o.field.set_state(field);o.surfaces_list.set_state(['dp-mid'])
   log('contour',o.get_state())
   try:o.options.node_values.set_state(False)
   except Exception as e:log('node values',e)
   log('verified',name,o.field.get_state(),o.surfaces_list.get_state())
  sa=a.solution.calculation_activity.solution_animations
  anim=group(sa,'dp-live')
  anim.animate_on.set_state('dp-vapor')
  anim.frequency_of.set_state('time-step');anim.frequency.set_state(10)
  target=Path(d)/'anim';target.mkdir(exist_ok=True)
  anim.storage_dir.set_state('anim')
  if 'front' in anim.view.allowed_values():anim.view.set_state('front')
  cfg=anim.get_state()
  assert cfg['animate_on']=='dp-vapor' and cfg['frequency']==10 and cfg['frequency_of']=='time-step'
  log('NATIVE',cfg)
  if not probe:
   try:g.contour['dp-vapor'].display();g.views.restore_view(view_name='front');g.views.auto_scale()
   except Exception as e:log('Display initial window',str(e))
  log('END')
 except Exception:
  log(traceback.format_exc())
  raise
