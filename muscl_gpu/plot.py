import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from math import pi

def plot_results_from_csv(csv_file, t_end, stride):
    # ---------- константы ----------
    PA_TO_MMHG = 1 / 133.322
    M3S_TO_MLS = 1e6
    M_TO_MM = 1000

    # ---------- загрузка ----------
    df = pd.read_csv(csv_file)
    df = df.sort_values(["t", "x"])
    df = df.iloc[::stride].copy()

    # ---------- координаты ----------
    x_vals = np.sort(df["x"].unique())
    x_left  = x_vals[0]
    x_mid   = x_vals[len(x_vals)//2]
    x_right = x_vals[-1]

    df_left  = df[df["x"] == x_left]
    df_mid   = df[df["x"] == x_mid]
    df_right = df[df["x"] == x_right]

    # ---------- время ----------
    t_plot = df_left["t"].values

    # ---------- давление (ИЗ CSV) ----------
    P_in  = df_left["P"].values  * PA_TO_MMHG
    P_mid = df_mid["P"].values   * PA_TO_MMHG
    P_out = df_right["P"].values * PA_TO_MMHG
    delta_P = P_in - P_out

    # ---------- расход ----------
    Q_in  = df_left["Q"].values  * M3S_TO_MLS
    Q_mid = df_mid["Q"].values   * M3S_TO_MLS
    Q_out = df_right["Q"].values * M3S_TO_MLS

    # ---------- радиус ----------
    r_mid_m = np.sqrt(df_mid["A"].values / pi)
    r_min_m = np.min(r_mid_m)
    delta_r = (r_mid_m - r_min_m) * M_TO_MM

    # ---------- графики ----------
    fig, axs = plt.subplots(2, 2, figsize=(13, 11.8))
    fig.suptitle("MUSCL solution (from solution.csv)", fontsize=16)

    # (a) давление
    axs[0, 0].plot(t_plot, P_in,  label="in")
    axs[0, 0].plot(t_plot, P_mid, label="mid")
    axs[0, 0].plot(t_plot, P_out, label="out")
    axs[0, 0].set_title("(a) Pressure")
    axs[0, 0].set_ylabel("P (мм рт.ст.)")
    axs[0, 0].legend()
    axs[0, 0].grid(True)

    # (b) ΔP
    axs[0, 1].plot(t_plot, delta_P)
    axs[0, 1].set_title("(b) Pressure Difference (In - Out)")
    axs[0, 1].set_ylabel("ΔP (мм рт.ст.)")
    axs[0, 1].grid(True)

    # (c) расход
    axs[1, 0].plot(t_plot, Q_in,  label="in")
    axs[1, 0].plot(t_plot, Q_mid, label="mid")
    axs[1, 0].plot(t_plot, Q_out, label="out")
    axs[1, 0].set_title("(c) Flow")
    axs[1, 0].set_ylabel("Q (мл/с)")
    axs[1, 0].legend()
    axs[1, 0].grid(True)

    # (d) радиус
    axs[1, 1].plot(t_plot, delta_r)
    axs[1, 1].set_title("(d) Radius Change at Midpoint")
    axs[1, 1].set_ylabel("Δr (мм)")
    axs[1, 1].grid(True)

    for ax in axs.flat:
        ax.set_xlabel("t (с)")
        ax.set_xlim(0, t_end)

    plt.tight_layout(rect=[0, 0.03, 1, 0.95])
    plt.show()


plot_results_from_csv("solution.csv", t_end=0.8, stride=100)
