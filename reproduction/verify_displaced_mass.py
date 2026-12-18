"""Verify the exact three-pair mass extrema; --full also checks all intervening masses."""
from collections import deque
import argparse
import os
from pathlib import Path
import subprocess
import sys

archive = Path(__file__).resolve().parent
source = archive / "src"
range_source = source / "displaced_mass_range"
parser = argparse.ArgumentParser(description=__doc__)
modes = parser.add_mutually_exclusive_group()
modes.add_argument("--full", action="store_true", help="also replay every interval cover, serially")
modes.add_argument("--smooth", action="store_true", help="also check the calibrated box with two smooth fits")
args = parser.parse_args()

env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONPATH=str(source))
for variable in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    env[variable] = "1"

def check(label, script, *arguments):
    print("Checking " + label, flush=True)
    command = [sys.executable, str(script), *map(str, arguments)]
    with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          env=env, text=True) as child:
        last_line = ""
        tail = deque(maxlen=10)
        milestone = 0
        for raw in child.stdout:
            last_line = raw.strip()
            tail.append(last_line)
            # Long covers print a closed-prefix count. Report 10% steps without host timing.
            fields = last_line.split()
            progress = None
            if len(fields) >= 7 and fields[1:2] == ["certified"] and fields[4:5] == ["of"]:
                progress = int(fields[3]) * 10 // int(fields[5])
            elif len(fields) >= 8 and fields[:2] == ["inner", "continuation"]:
                band = int(fields[2])+1
                completed = int(fields[3])
                total = int(fields[5])
                progress = (band*total+completed)*10 // (19*total)
            if progress is not None:
                if progress > milestone and progress < 10:
                    milestone = progress
                    print("  " + label + " " + str(10*progress) + "%", flush=True)
        return_code = child.wait()
    if return_code or not last_line.startswith("PASS"):
        print("\n".join(tail), file=sys.stderr)
        raise SystemExit(f"Failed {label}, exit {return_code}. Last output: {last_line}")
    print(last_line, flush=True)

check("lower-tail clock exclusion", source/"check_shifted_soft_cut.py")
check("attained lower endpoint and regular return", source/"check_shifted_lower_endpoint.py")
check("fourth pair at the two mass endpoints", source/"check_endpoint_fourth.py")
if args.full:
    check("outer continuation near the generating mass", range_source/"range_outer_replay.py",0,1000)
    check("causal slopes up to and including zero mass offset",range_source/"range_endpoint.py")
    check("absolute first-mark times near the generating mass", range_source/"range_inner_sweep.py",0,12500)
    check("intermark times near the minimum", range_source/"clock_centered.py","low")
    check("intermark times on the intermediate band", range_source/"clock_centered.py","high")
    check("inner turns and absolute times away from the generating mass", range_source/"sharp_core_sweep.py",-1,18)
    check("pressure and dominant energy in the outer interpolation",range_source/"positive_pressure_cover.py")
if args.full or args.smooth:
    check("six-coordinate box of smooth alternatives", range_source/"robust_box_centered.py","1e-6")
summary = "exact mass extrema and fourth-pair checks"
if args.full:
    summary = "full interval and smooth-fit calculations"
elif args.smooth:
    summary = "exact mass extrema, fourth-pair and smooth-fit checks"
print("PASS " + summary, flush=True)
