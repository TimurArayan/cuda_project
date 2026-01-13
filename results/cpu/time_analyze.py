import glob
import re
import matplotlib.pyplot as plt

def parse_timing_file(fname):
    data = {}
    with open(fname, "r") as f:
        for line in f:
            if "=" in line:
                key, val = line.split("=")
                data[key.strip()] = val.strip()

    Nx = int(data["Nx"])
    rhs_avg = float(data["RHS avg"].replace("s", ""))
    step_avg = float(data["Step avg"].replace("s", ""))

    return Nx, rhs_avg, step_avg


# ---------- чтение всех файлов ----------
files = sorted(glob.glob("timing_cpu_*.txt"),
               key=lambda s: int(re.search(r"\d+", s).group()))

Nx_list = []
rhs_ms = []
other_ms = []
step_ms = []

for f in files:
    Nx, rhs, step = parse_timing_file(f)

    Nx_list.append(Nx)
    rhs_ms.append(rhs * 1e3)                 # сек → мс
    step_ms.append(step * 1e3)
    other_ms.append((step - rhs) * 1e3)


# ---------- график ----------
plt.figure()
plt.plot(Nx_list, rhs_ms, label="RHS")
plt.plot(Nx_list, other_ms, label="Прочие операции")
plt.plot(Nx_list, step_ms, label="Полный шаг")

plt.xlabel(r"$N_x$")
plt.ylabel("Время на шаг, мс")
plt.legend()
plt.grid(True)

plt.savefig("cpu_plot.png", dpi=300, bbox_inches="tight")
plt.show()


# ---------- LaTeX-таблица ----------
print("\nLaTeX таблица:\n")
print(r"\begin{tabular}{|c|c|c|c|}")
print(r"\hline")
print(r"$N_x$ & Время RHS (мс) & Прочие операции (мс) & Общее время шага (мс) \\ \hline")

for Nx, rhs, other, step in zip(Nx_list, rhs_ms, other_ms, step_ms):
    print(f"{Nx} & {rhs:.4f} & {other:.4f} & {step:.4f} \\\\ \\hline")

print(r"\end{tabular}")
