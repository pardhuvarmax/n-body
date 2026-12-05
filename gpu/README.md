# gpu/
CUDA direct-summation kernel (FP64/FP32, shared-memory tiling), run on a **Google Colab GPU** (the laptop has no NVIDIA stack).
* `nbody_gpu.cu` – the kernel and benchmark (device info, accuracy vs a host double-precision sum, timings, CSV).
* `make_wrapper.py` → `colab_bench.py` – self-contained script that compiles and runs the kernel on the Colab VM.
* Run: `colab run --gpu T4 --timeout 900 gpu/colab_bench.py` (Google's `google-colab-cli`; sign in once with any command, e.g. `colab usage`).
* Results (Tesla T4, CUDA 13.0): `output/exp/gpu_t4_colab.csv`, device info in `output/exp/gpu_t4_colab_device.txt`.
The GPU numbers are from a different machine than all other timings; see the paper's GPU subsection for caveats.
