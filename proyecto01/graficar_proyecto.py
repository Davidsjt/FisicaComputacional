"""
Lee resultados_todos.dat (b, t, x, v, E_mech, E_dis) y grafica:
 - Para cada b: x(t) num vs analítico, v(t), E_mech(t) y E_dis(t)
 - Figura combinada x(t) para todos los b
Además calcula errores L2 y max en x(t) y guarda resumen en CSV.
"""
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import os

# -------- Parámetros físicos (deben coincidir con el Fortran) --------
m = 0.5
k = 4.0
b_crit = 2.0 * np.sqrt(m * k)

# -------- Archivos --------
datafile = "resultados_todos.dat"   # creado por Fortran
summary_out = "errores_resumen.csv"
plots_dir = "plots"
os.makedirs(plots_dir, exist_ok=True)

# -------- Cargar datos --------
try:
    data = np.loadtxt(datafile, comments="#")
except Exception as e:
    raise SystemExit(f"No pude leer '{datafile}': {e}")

# columnas: b, t, x, v, E_mech, E_dis
b_all = data[:,0]
t_all = data[:,1]
x_all = data[:,2]
v_all = data[:,3]
E_all = data[:,4]
Edis_all = data[:,5]

b_vals = np.unique(b_all)
print("Valores de b encontrados:", b_vals)

# organizar por b
sims = {}
for b in b_vals:
    mask = b_all == b
    # asegurar orden por tiempo (en caso de que no esté ordenado)
    idx_sort = np.argsort(t_all[mask])
    t = t_all[mask][idx_sort]
    x = x_all[mask][idx_sort]
    v = v_all[mask][idx_sort]
    E = E_all[mask][idx_sort]
    Edis = Edis_all[mask][idx_sort]
    sims[b] = {"t": t, "x": x, "v": v, "E": E, "Edis": Edis}

# -------- solución analítica (posición y velocidad) --------
def analytic_solution(m, k, b, x0, v0, t):
    gamma = b / (2.0 * m)
    omega0 = np.sqrt(k / m)
    t = np.asarray(t)
    if gamma < omega0 - 0.0:
        # subamortiguado
        omega_d = np.sqrt(max(0.0, omega0**2 - gamma**2))
        C1 = x0
        C2 = (v0 + gamma * x0) / omega_d
        x_a = np.exp(-gamma * t) * (C1 * np.cos(omega_d * t) + C2 * np.sin(omega_d * t))
        v_a = np.exp(-gamma * t) * (
            -gamma * (C1 * np.cos(omega_d * t) + C2 * np.sin(omega_d * t))
            + (-C1 * omega_d * np.sin(omega_d * t) + C2 * omega_d * np.cos(omega_d * t))
        )
    elif np.isclose(gamma, omega0, atol=1e-12):
        # críticamente amortiguado
        C1 = x0
        C2 = v0 + gamma * x0
        x_a = (C1 + C2 * t) * np.exp(-gamma * t)
        v_a = (C2 - gamma * (C1 + C2 * t)) * np.exp(-gamma * t)
    else:
        # sobreamortiguado
        s = np.sqrt(gamma**2 - omega0**2)
        r1 = -gamma + s
        r2 = -gamma - s
        A = (v0 - r2 * x0) / (r1 - r2)
        B = x0 - A
        x_a = A * np.exp(r1 * t) + B * np.exp(r2 * t)
        v_a = A * r1 * np.exp(r1 * t) + B * r2 * np.exp(r2 * t)
    return x_a, v_a

# Condiciones iniciales (coincidir con Fortran)
x0 = 1.0
v0 = 0.0

# -------- Recorremos cada simulación y generamos gráficos y métricas --------
summary_rows = []
for b, dat in sims.items():
    t = dat["t"]
    x_num = dat["x"]
    v_num = dat["v"]
    E_num = dat["E"]
    Edis_num = dat["Edis"]

    # clasificar régimen
    if np.isclose(b, b_crit, atol=1e-9):
        regime = "Crítico"
    elif b < b_crit:
        regime = "Subamortiguado"
    else:
        regime = "Sobreamortiguado"

    # Solución analítica
    x_ana, v_ana = analytic_solution(m, k, b, x0, v0, t)

    # Errores en x: L2 (normalizado por duración) y máximo
    # L2 = sqrt( integral (x_num-x_ana)^2 dt / (T) )
    T = t[-1] - t[0] if t[-1] > t[0] else 1.0
    err_sq = np.trapz((x_num - x_ana)**2, t)
    err_L2 = np.sqrt(err_sq / T)
    err_max = np.max(np.abs(x_num - x_ana))

    # Verificación energética: recomputar E_dis a partir de v (trapecio)
    Edis_check = b * np.trapz(v_num**2, t)
    E_mech0 = E_num[0]
    E_mech_final = E_num[-1]
    residuo = E_mech0 - (E_mech_final + Edis_check)

    # Guardamos fila resumen
    summary_rows.append({
        "b": b,
        "regimen": regime,
        "L2_x": err_L2,
        "Max_x": err_max,
        "E_mech0": E_mech0,
        "E_mech_final": E_mech_final,
        "E_dis_final": Edis_check,
        "residuo": residuo
    })

    # -------- Graficas por b ----------
    fig, axs = plt.subplots(3,1, figsize=(8,10), sharex=True)
    fig.suptitle(f"b = {b:.6f}  ({regime})", fontsize=14)

    # x(t) comparacion
    axs[0].plot(t, x_num, label="numérico")
    axs[0].plot(t, x_ana, "--", label="analítico")
    axs[0].set_ylabel("x (m)")
    axs[0].legend()
    axs[0].grid(True)

    # v(t)
    axs[1].plot(t, v_num, label="numérico")
    axs[1].plot(t, v_ana, "--", label="analítico")
    axs[1].set_ylabel("v (m/s)")
    axs[1].legend()
    axs[1].grid(True)

    # Energías: E_mech y E_dis
    axs[2].plot(t, E_num, label="E_mech (num)")
    axs[2].plot(t, Edis_num, label="E_dis acumulada (Fortran)")
    axs[2].plot(t, np.full_like(t, E_num[0]), ":", label="E_mech(0)")
    axs[2].set_ylabel("E (J)")
    axs[2].set_xlabel("t (s)")
    axs[2].legend()
    axs[2].grid(True)

    plt.tight_layout(rect=[0,0,1,0.96])
    fname = os.path.join(plots_dir, f"sim_b_{b:.6f}.png".replace('+','p').replace('-','m'))
    plt.savefig(fname, dpi=150)
    print(f"Guardada figura: {fname}")
    plt.close(fig)

# -------- Figura combinada x(t) para todos los b --------
plt.figure(figsize=(8,4))
for b, dat in sims.items():
    plt.plot(dat["t"], dat["x"], label=f"b={b:.6f}")
plt.title("Comparación: posición x(t) para distintos b")
plt.xlabel("Tiempo (s)")
plt.ylabel("x (m)")
plt.legend()
plt.grid(True)
fname = os.path.join(plots_dir, "x_comparacion_todos_b.png")
plt.savefig(fname, dpi=150)
print(f"Guardada figura combinada: {fname}")
plt.close()

# -------- Guardar resumen en CSV --------
df = pd.DataFrame(summary_rows)
df = df[["b","regimen","L2_x","Max_x","E_mech0","E_mech_final","E_dis_final","residuo"]]
df.to_csv(summary_out, index=False)
print(f"Resumen guardado en: {summary_out}")
print(df.to_string(index=False))

