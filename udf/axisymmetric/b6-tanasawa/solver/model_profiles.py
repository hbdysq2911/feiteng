"""Compile-time model profiles and CFF history identifiers for the axisymmetric branch."""

UDM_COUNT = 72
PROFILES = {
    "tanasawa-ml": (2, 1, 0),
}


def compile_definitions(profile):
    closure, film, pressure = PROFILES[profile]
    return {
        "PM_MACRO_CLOSURE": closure,
        "PM_FILM_ENABLED": film,
        "PM_MACRO_TSAT_PRESSURE": pressure,
    }


def history_signature(profile):
    closure, film, _ = PROFILES[profile]
    return 63100 + 10 * closure + film
