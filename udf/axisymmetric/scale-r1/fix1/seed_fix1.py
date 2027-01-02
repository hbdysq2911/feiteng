"""Only for a fresh step-100 preheat before the first accepted boiling step."""
from pathlib import Path
import contextlib
@contextlib.contextmanager
def prepared_grid(sm,options):
    from follow_interface import select_interface
    from server import store
    original=sm.apply_seed
    def seed(solver,work,**kw):
        if Path(work).name!='seed_refined' or not sm.same_clock(sm.native_clock(solver),(.1,100)):
            raise ValueError('Only seed at growth-zero, on the verified preheat')
        if kw.get('seed_vapor_temperature') is None:raise ValueError('Missing vapor temperature')
        parent=Path(work).parent
        original(solver,parent/'seed_indicator',patch_pressure=False)
        receipt=sm.refine_interface(solver,parent/'mesh_initial',levels=options['levels'],
                  buffer_layers=options['buffer'],protect_walls=True,interface_selector=select_interface,
                  max_active_cells=options['max_cells'])
        record=original(solver,work,**kw)
        store(parent/'diagnostics/initial_grid_fix1.json',
              dict(strategy='indicator, protected mesh refinement, exact seed and density history',
                   levels=options['levels'],buffer=options['buffer'],time=.10,step=100,grid=receipt))
        return record
    sm.apply_seed=seed
    try:yield
    finally:sm.apply_seed=original
