"""Build measurement-only CPU objects outside the solver and link the stock native adapter."""
import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess

from calibrate import LAWS, OUT, ROOT
from drop import pair_zero


def arguments(command):
    parts = shlex.split(command, posix=False)
    return [(v[1:-1] if v.startswith('"') and v.endswith('"') else v).replace('\\"','"') for v in parts]


def replace_once(text, old, new, count=1):
    if text.count(old) != count:
        raise ValueError("The upstream CPU source changed at "+old)
    return text.replace(old,new)


def build(name):
    law = LAWS[name]
    native = ROOT.parent/"sphandipc"
    folder = OUT/"build"/name
    folder.mkdir(parents=True, exist_ok=True)
    build_dir = native/"build"
    binaries = native/".tools/w64devkit/bin"
    env = dict(os.environ,PATH=str(binaries)+os.pathsep+os.environ["PATH"])
    compile_commands = json.loads((build_dir/"compile_commands.json").read_bytes())
    objects = []
    for stem in ("particle_potential","surface_energy"):
        source = native/"src"/(stem+".cpp")
        code = source.read_text(encoding="utf8")
        if stem == "particle_potential":
            code = replace_once(code,"repulsion_cutoff_ratio*c.diameter",f"{law['cutoff']!r}*c.diameter",2)
        elif law["model"] == "deficit":
            code = replace_once(code,"const double d=deficit[i];",f"const double d=deficit[i]-{law['deadzone']!r};")
        else:
            # Retain the current-area wall wetting term, replacing only the liquid-gas term.
            insert = (Path(__file__).parent/"pair.inc").read_text(encoding="utf8")
            insert = replace_once(insert,"@PAIR_ZERO@",repr(float(pair_zero())))
            code = replace_once(code,"    std::vector<Row> rows(",insert+"\n    std::vector<Row> rows(")
            code = replace_once(code,"        const double d=deficit[i];","        const double d=0;")
        local = folder/source.name
        local.write_text(code,encoding="utf8")
        command, = (r["command"] for r in compile_commands if Path(r["file"]) == source)
        cc = arguments(command)
        obj = folder/(stem+".o")
        cc[cc.index("-o")+1] = str(obj)
        cc[cc.index("-c")+1] = str(local)
        cc.insert(1,"-I"+str(native/"src"))
        subprocess.run(cc,cwd=build_dir,env=env,check=True)
        objects.append(str(obj))
    commands = subprocess.check_output([binaries/"ninja","-t","commands","sphipc_benchmark_cpu.exe"],
                                       cwd=build_dir,env=env,text=True).splitlines()
    link = arguments(commands[-1].split("cd . && ",1)[1].split(" && cd .",1)[0])
    link[link.index("-o")+1] = str(folder/"probe.exe")
    at = link.index("libsphipc_adapter.a")
    link[at:at] = objects
    subprocess.run([v for v in link if not v.startswith("-Wl,--out-implib")],cwd=build_dir,env=env,check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate",choices=LAWS)
    build(parser.parse_args().candidate)
