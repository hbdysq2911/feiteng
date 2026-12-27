import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
"""Rebuild the packaged Win64 2ddp UDF with the installed Fluent 2025 R1 toolchain."""
import argparse
from datetime import datetime, timezone
import os
from pathlib import Path
import shutil
import subprocess

from model_profiles import PROFILES, compile_definitions
from run_portable import ROOT, LIB, find_fluent, load_json, sha, write_json

FLAGS=("/O2","/fp:precise","/clang:-ffp-contract=off")
EXPECTED=("2ddp_host","2ddp_node")


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--fluent", help="Override the configured Fluent executable")
    cli.add_argument("--profile", choices=(*PROFILES, "all"), default="adaptive-lee")
    args=cli.parse_args()
    config=load_json(ROOT.parent/"config.json")
    fluent=find_fluent(args.fluent or config["fluent_exe"])
    fluent_root=fluent.parents[2]
    templates=fluent_root/"fluent25.1.0/src/udf"
    script=(templates/"sconstruct.udf").read_text(encoding="utf-8")
    marker="env['EXTRAFLAGS'] = ['/clang:-std=c99']"
    if script.count(marker)!=1:
        raise RuntimeError("Fluent 2025 R1 SCons template is unavailable or differs")
    sources=ROOT/"udf/source"
    paths=sorted(x for x in sources.iterdir() if x.is_file() and x.suffix in (".c",".h") and x.name!="acceptance_audit.c")
    required=("axi_harness_sync.c","batch_io.c","model.c",
              "departure_watch.h","film_reservoir.h",
              "interface_heat.h","film_interface_overlap.h")
    if tuple(sorted(p.name for p in paths))!=tuple(sorted(required)):
        raise ValueError("The interface-heat UDF source/header files must be in the same directory")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S_%fZ")
    selected=PROFILES if args.profile=="all" else (args.profile,)
    registry_file=ROOT/"udf/build_index.json"
    registry=load_json(registry_file) if registry_file.is_file() else {}
    for profile in selected:
        flags=(*FLAGS, *(f"/D{name}={value}" for name,value in compile_definitions(profile).items()))
        variant_script=script.replace(marker, marker+f"\nenv['CFLAGS'] += {list(flags)!r}")
        out=ROOT/"builds"/stamp/profile/LIB
        compile_library(out, paths, fluent_root, fluent, templates, variant_script, flags, profile)
        registry[profile]=out.relative_to(ROOT).as_posix()
        write_json(registry_file,registry)


def compile_library(out, paths, fluent_root, fluent, templates, script, flags, profile):
    parts=out/"src"
    parts.mkdir(parents=True)
    for file in paths:
        shutil.copy2(file,parts/file.name)
    env=dict(os.environ,FLUENT_INC=str(fluent_root))
    binaries={}
    for mode in EXPECTED:
        target=out/"win64"/mode
        target.mkdir(parents=True)
        (target/"SConstruct").write_text(script,encoding="utf-8")
        shutil.copy2(templates/"scons_builtin.bat",target/"scons.bat")
        def form(suffix):
            return "".join(" $(SRC)"+file.name for file in paths if file.suffix==suffix)
        (target/"user.txt").write_text(f"""VERSION='{mode}'
FLUENT_ARCH='win64'
FLUENT_RELEASE='fluent25.1.0'
CSOURCES='{form(".c")}'
HSOURCES='{form(".h")}'
GPU_SUPPORT='off'
""",encoding="ascii")
        logfile=target/"build.log"
        with logfile.open("wb") as stream:
            command=[os.environ.get("ComSpec","cmd.exe"),"/d","/c","scons.bat"]
            completed=subprocess.run(command,cwd=target,env=env,stdout=stream,
                                     stderr=subprocess.STDOUT,check=False)
        dll=target/"libudf.dll"
        if completed.returncode or not dll.is_file():
            raise RuntimeError(f"Build failed. See {logfile}")
        binaries[mode]=sha(dll)
    write_json(out/"build_receipt.json",{"fluent":str(fluent),"flags":flags,"profile":profile,
            "definitions":compile_definitions(profile),
            "source_sha256":{x.name:sha(parts/x.name) for x in paths},"dll_sha256":binaries})
    print(f'Library ready: {out.relative_to(ROOT).as_posix()}',flush=True)


if __name__=="__main__":
    main()