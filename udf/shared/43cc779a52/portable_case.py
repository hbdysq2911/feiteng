"""Keep only portable output metadata in the fixed, validated reference CFF pair."""
import json
from pathlib import Path
import re
import shutil

import h5py
import numpy as np

ABSOLUTE = re.compile(r'"([A-Za-z]:[/\\][^"\r\n]+|\\\\[^"\r\n]+)"')
RUN_TOKEN = "@RUN_LOCATION@"
MATCH_EXPORTS = "export/automatic"


def quote(value):
    return json.dumps(str(value), ensure_ascii=False)


def replace_form(text, name, value, *, required=False):
    match = re.search(r"(?m)^\(" + re.escape(name) + r"(?=\s)", text)
    if not match:
        if required:
            raise ValueError(f"Missing Fluent form: {name}")
        return text
    level = 0
    quoted = False
    escape = False
    for index in range(match.start(), len(text)):
        char = text[index]
        if quoted:
            if escape:
                escape = False
            elif char == "\\":
                escape = True
            elif char == '"':
                quoted = False
        elif char == '"':
            quoted = True
        elif char == "(":
            level += 1
        elif char == ")":
            level -= 1
            if not level:
                return text[:match.start()] + f"({name} {value})" + text[index+1:]
    raise ValueError(f"Unterminated Fluent form: {name}")


def portable_settings(text, *, sources):
    # The fixed case has no external material profiles. Relocate its stored
    # old output names and declared UDF inputs before providing a new run root.
    def portable(match):
        tail = match[1].replace("\\", "/").rstrip("/").rsplit("/", 1)[-1]
        return quote(f"{RUN_TOKEN}/legacy_redirect/{tail}")

    text = ABSOLUTE.sub(portable, text)
    for name,value in (
        (MATCH_EXPORTS, "()"),
        ("monitor/commands","()"),
        ("autosave/solution-points", "()"),
        ("autosave/frequency/data", "0"),
        ("autosave/flow-time-freq/data", "0.0"),
        ("autosave/filename", quote(f"{RUN_TOKEN}/fields/transient")),
        ("monitor/monitorsets", "()"),
    ):
        text = replace_form(text,name,value)
    if sources:
        files = lambda suffix:" ".join(quote(f"{RUN_TOKEN}/ml_tana_axi/src/{x.name}")
                                       for x in sorted(Path(sources).glob("*"+suffix)))
        listing=f'(("ml_tana_axi" (source {files(".c")}) (header {files(".h")})))'
        text = replace_form(text,"udf/compile/files",listing,required=True)
    if ABSOLUTE.search(text):
        raise ValueError("A historical quoted absolute path remains")
    return text


def rewrite_cff(source, destination, *, setting_transform, verify=False):
    shutil.copy2(source,destination)
    changes = []
    with h5py.File(destination,"r+") as handle:
        group=handle["settings"]
        for name,dataset in list(group.items()):
            if dataset.dtype.kind not in "SO" or dataset.shape != (1,):
                continue
            payload=dataset[0]
            if not isinstance(payload,bytes):
                continue
            old=payload.decode("utf-8", errors="surrogateescape")
            new=setting_transform(name,old)
            if new==old:
                continue
            changes.append(name)
            value=new.encode("utf-8", errors="surrogateescape")
            attrs=dict(dataset.attrs)
            del group[name]
            out=group.create_dataset(name,data=np.asarray([value],dtype=f"S{len(value)+1}"))
            for key,item in attrs.items():
                out.attrs[key]=item
    if verify:
        with h5py.File(source,"r") as ref,h5py.File(destination,"r") as out:
            def compare(name, entry):
                if not isinstance(entry,h5py.Dataset) or name.startswith("settings/"):
                    return
                if entry.dtype.kind in "fc":
                    same=np.array_equal(entry[()],out[name][()],equal_nan=True)
                else:
                    same=np.array_equal(entry[()],out[name][()])
                if not same:
                    raise ValueError(f"Non-metadata CFF data changed: {name}")
            ref.visititems(compare)
    return changes


def clock(path):
    with h5py.File(path,"r") as handle:
        text=bytes(handle["settings/Data Variables"][0]).decode("utf-8", errors="surrogateescape")
    def field(key, conversion):
        result=re.search(r"(?m)^\("+key+r"\s+([^\s)]+)\)",text)
        if not result:
            raise ValueError(f"Missing {key} in {path}")
        return conversion(result[1])
    return field("flow-time",float),field("time-step",int)


def prepare_at_run(case, data, target, sources):
    run_dir=target.parent
    prefix=run_dir.as_posix()
    case_out=target.with_suffix(".cas.h5")
    data_out=target.with_suffix(".dat.h5")
    def localize(key,text):
        if key=="Rampant Variables":
            return portable_settings(text,sources=sources).replace(RUN_TOKEN,prefix)
        if key=="Data Variables":
            return ABSOLUTE.sub(quote(f"{prefix}/legacy_redirect/fluent"),text).replace(RUN_TOKEN,prefix)
        if key=="Case File":
            return case_out.name
        return text.replace(RUN_TOKEN,prefix)
    rewrite_cff(case,case_out,setting_transform=localize)
    rewrite_cff(data,data_out,setting_transform=localize)
    return case_out,data_out