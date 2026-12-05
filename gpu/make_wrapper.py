#!/usr/bin/env python3
"""Generate colab_bench.py (self-contained, to be run with `colab run --gpu T4 gpu/colab_bench.py`) from nbody_gpu.cu."""
import pathlib
here = pathlib.Path(__file__).resolve().parent
src = (here / "nbody_gpu.cu").read_text()
wrapper = '''# Runs on a Colab GPU VM: compiles the CUDA benchmark with nvcc and prints the results (CSV lines start with "CSV,").
import os, shutil, subprocess, sys
CU = %r
def sh(cmd):
    print("$", cmd, flush=True); r = subprocess.run(cmd, shell=True, capture_output=True, text=True); print(r.stdout + r.stderr, flush=True); return r
sh("nvidia-smi --query-gpu=name,driver_version,compute_cap,memory.total --format=csv")
nvcc = shutil.which("nvcc") or ("/usr/local/cuda/bin/nvcc" if os.path.exists("/usr/local/cuda/bin/nvcc") else None)
if not nvcc: print("NO_NVCC: no CUDA compiler on this VM"); sys.exit(2)
sh(nvcc + " --version")
cc = subprocess.run("nvidia-smi --query-gpu=compute_cap --format=csv,noheader", shell=True, capture_output=True, text=True).stdout.strip().split()[0].replace(".", "")
os.makedirs("/content/gpu", exist_ok=True); open("/content/gpu/nbody_gpu.cu", "w").write(CU)
r = sh(f"{nvcc} -O3 -arch=sm_{cc} -o /content/gpu/nbody_gpu /content/gpu/nbody_gpu.cu")
if r.returncode: print("COMPILE_FAILED"); sys.exit(3)
r = sh("/content/gpu/nbody_gpu /content/gpu/gpu_bench.csv")
print("RUN_RC", r.returncode)
''' % src
(here / "colab_bench.py").write_text(wrapper)
print("wrote", here / "colab_bench.py", len(wrapper), "bytes")
