import os
import re
import matplotlib.pyplot as plt

BASE_DIR = "."
CPU_DIR = os.path.join(BASE_DIR, "cpu")
GPU_DIR = os.path.join(BASE_DIR, "gpu")

def read_timing(fname):
    data = {}
    with open(fname, "r") as f:
        for line in f:
            if "=" in line:
                key, val = line.split("=")
                data[key.strip()] = float(val.strip().split()[0])
    return data

def collect_results(dir_path, prefix):
    results = {}
    for file in os.listdir(dir_path):
        if file.startswith(prefix) and file.endswith(".txt"):
            Nx = int(re.findall(r"\d+", file)[-1])
            results[Nx] = read_timing(os.path.join(dir_path, file))
    return results

cpu = collect_results(CPU_DIR, "timing_cpu")
gpu = collect_results(GPU_DIR, "timing_gpu")

Nx_list = sorted(set(cpu.keys()) & set(gpu.keys()))

# arrays
cpu_step = []
gpu_step = []
cpu_rhs  = []
gpu_rhs  = []

speedup_step = []
speedup_rhs  = []

for Nx in Nx_list:
    cpu_step.append(cpu[Nx]["Step avg"] * 1e3)
    gpu_step.append(gpu[Nx]["Step avg"] * 1e3)

    cpu_rhs.append(cpu[Nx]["RHS avg"] * 1e3)
    gpu_rhs.append(gpu[Nx]["RHS avg"] * 1e3)

    speedup_step.append(cpu[Nx]["Step avg"] / gpu[Nx]["Step avg"])
    speedup_rhs.append(cpu[Nx]["RHS avg"]  / gpu[Nx]["RHS avg"])

# ===== PLOTS =====

plt.figure()
plt.plot(Nx_list, speedup_step, marker="o", label="Ускорение по шагу")
plt.plot(Nx_list, speedup_rhs, marker="s", label="Ускорение RHS")
plt.xscale("log")
plt.xlabel(r"$N_x$")
plt.ylabel("Ускорение")
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.savefig("speedup_cpu_gpu.png", dpi=200)

plt.figure()
plt.plot(Nx_list, cpu_rhs, marker="o", label="CPU RHS")
plt.plot(Nx_list, gpu_rhs, marker="s", label="GPU RHS")
plt.xscale("log")
plt.xlabel(r"$N_x$")
plt.ylabel("Время RHS, мс")
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.savefig("rhs_time_cpu_gpu.png", dpi=200)

# ===== TABLE (LaTeX-friendly) =====
print("\nLaTeX table:")
print(r"\begin{tabular}{|c|c|c|c|}")
print(r"\hline")
print(r"$N_x$ & $S_{\text{RHS}}$ & $S_{\text{step}}$ \\ \hline")

for i, Nx in enumerate(Nx_list):
    print(f"{Nx} & {speedup_rhs[i]:.2f} & {speedup_step[i]:.2f} \\\\ \\hline")

print(r"\end{tabular}")
