# Axis8 R1

Use the repository exporter with ID axis8-r1 to materialize the shared B6 files and this extension. The reference source tree is cases/A1000. Its departure_watch.h embeds scale_observe.h before the accepted callback. Do not include that fragment twice. Rebuild via solver/build_udf.py with the tanasawa-ml profile for Fluent 25.1 win64 2ddp. The public B6 locator uses AWP_ROOT251 or ProgramFiles.

Each job drives an isolated Fluent session. For each additional case set SCALE_R1 in solver/seed_mesh.py and adjust PIT_WALL_AXIAL_START to 0.010 minus 0.00020 times the scale in metres. Supply independently qualified preheat inputs, geometry metadata, profile, binary and verification receipts. The public sources omit cases, data, DLLs, commercial software, Python environment, private parameters and logs. The private distribution also provides the command launchers and eight sets of inputs.

The observer measures revolved pit and pool vapor volumes on rank zero after commit. The controller stores accepted steps with parent pointers to distinguish retries from the checkpoint lineage. The axis correction is nonphysical and logged separately. The scheduling test and synthetic event check in test_queue.py do not require Fluent.
