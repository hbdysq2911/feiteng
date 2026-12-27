UDM_COUNT=72
PROFILES={"adaptive-lee":(1,0)}
def compile_definitions(profile):
    mode,fixture=PROFILES[profile]
    return dict(PM_MACRO_CLOSURE=2,PM_FILM_ENABLED=1,PM_MACRO_TSAT_PRESSURE=0,PM_LEE_MODE=mode,PM_FIXTURE=fixture)
def history_signature(profile):
    mode,fixture=PROFILES[profile]
    return 27121+10*mode if mode and not fixture else 23121
