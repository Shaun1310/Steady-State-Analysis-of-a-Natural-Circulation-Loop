# Natural circulation loop (heater at the bottom, cooler at the top)
# Part A: water properties fixed at 30 C
# Part B: water temperature worked out from the cooler
#
# Install once:  pip install matplotlib CoolProp

import math
import matplotlib.pyplot as plt
from CoolProp.CoolProp import PropsSI

# ---------------- Given data ----------------
D = 0.010            # inside diameter of loop pipe (m)
Q = 1000             # heater power (W)
g = 9.81             # gravity (m/s2)
A = math.pi * D**2 / 4                   # flow area of loop pipe (m2)

Lc = 0.8             # cooler length (m)
D_inner = 0.012      # cooler inner tube, outside diameter (m)
D_outer = 0.020      # cooler outer tube, inside diameter (m)
k_steel = 15         # conductivity of stainless steel (W/m.K), assumed
T_in = 10            # cooling water inlet temperature (C)
cooling_flow = 40 / 60000                # 40 litres/min in m3/s

heights = list(range(2, 101, 5))         # H = 2, 7, 12, ... 97 m


# ---------------- Small helper functions ----------------
def water(T):
    """Properties of water at temperature T (C)."""
    T_kelvin = T + 273.15
    P = 101325                                            # 1 atm
    rho = PropsSI("D", "T", T_kelvin, "P", P, "Water")    # density
    mu = PropsSI("V", "T", T_kelvin, "P", P, "Water")     # viscosity
    cp = PropsSI("C", "T", T_kelvin, "P", P, "Water")     # specific heat
    k = PropsSI("L", "T", T_kelvin, "P", P, "Water")      # conductivity
    beta = PropsSI("ISOBARIC_EXPANSION_COEFFICIENT",
                   "T", T_kelvin, "P", P, "Water")        # expansion coefficient
    return rho, mu, cp, k, beta


def reynolds_number(H, rho, mu, cp, beta):
    """Balance between buoyancy and pipe friction."""
    Lt = 2 * H + 3.2                                      # total loop length
    Grm = D**3 * rho**2 * beta * g * Q * H / (A * mu**3 * cp)

    Re = (2 * Grm / (64 * Lt / D)) ** (1 / 2)             # laminar: f = 64/Re
    if Re > 2000:
        Re = (2 * Grm / (0.316 * Lt / D)) ** (1 / 2.75)   # turbulent: f = 0.316/Re^0.25
    return Re


def nusselt(Re, Pr):
    """Gnielinski correlation for heat transfer."""
    f = (0.79 * math.log(Re) - 1.64) ** -2
    top = (f / 8) * (Re - 1000) * Pr
    bottom = 1 + 12.7 * (f / 8) ** 0.5 * (Pr ** (2 / 3) - 1)
    return top / bottom


# ---------------- Part A: fixed properties at 30 C ----------------
rho, mu, cp, beta = 995.7, 0.798e-3, 4178, 3.03e-4

flow_A, Re_A, dT_A = [], [], []

print("PART A")
print("  H(m)    Re    flow(LPM)  dT(C)")
for H in heights:
    Re = reynolds_number(H, rho, mu, cp, beta)
    V = Re * mu / (rho * D)                 # velocity (m/s)
    flow = V * A * 60000                    # litres per minute
    dT = Q / (rho * A * V * cp)             # temperature rise in heater (C)

    Re_A.append(Re)
    flow_A.append(flow)
    dT_A.append(dT)
    print(f"{H:5d} {Re:7.0f} {flow:9.3f} {dT:8.2f}")


# ---------------- Part B: temperature set by the cooler ----------------
# Idea: guess the average loop temperature, calculate everything,
# get a better temperature, and repeat until it stops changing.

# The cooling water side is the same for every height
rho_c, mu_c, cp_c, k_c, _ = water(T_in)
gap_area = math.pi / 4 * (D_outer**2 - D_inner**2)     # ring-shaped flow area
gap_size = D_outer - D_inner                           # hydraulic diameter
V_c = cooling_flow / gap_area
Re_c = rho_c * V_c * gap_size / mu_c
h_outside = nusselt(Re_c, mu_c * cp_c / k_c) * k_c / gap_size
T_out = T_in + Q / (rho_c * cooling_flow * cp_c)       # cooling water outlet

flow_B, T_hot, T_cold = [], [], []

print("\nPART B")
print("  H(m)    Re    flow(LPM)  T_hot  T_cold")
for H in heights:
    T_avg = 50                                          # first guess (C)

    for step in range(100):
        # 1. flow in the loop at this temperature
        rho, mu, cp, k, beta = water(T_avg)
        Re = reynolds_number(H, rho, mu, cp, beta)
        V = Re * mu / (rho * D)
        dT = Q / (rho * A * V * cp)

        # 2. thermal resistance of cooler: inside water + steel wall + outside water
        h_inside = nusselt(Re, mu * cp / k) * k / D
        R_inside = 1 / (h_inside * math.pi * D * Lc)
        R_wall = math.log(D_inner / D) / (2 * math.pi * k_steel * Lc)
        R_outside = 1 / (h_outside * math.pi * D_inner * Lc)
        R_total = R_inside + R_wall + R_outside

        # 3. temperature difference needed to remove Q (log mean)
        LMTD = Q * R_total

        # 4. cold leg temperature (counter-flow heat exchanger, rearranged)
        X = dT - (T_out - T_in)
        Tc = T_in + X / (math.exp(X / LMTD) - 1)
        Th = Tc + dT

        # 5. better guess for the average temperature
        T_new = (Th + Tc) / 2
        if abs(T_new - T_avg) < 0.001:
            break
        T_avg = (T_avg + T_new) / 2
    else:
        print("Warning: did not converge at H =", H)

    flow = V * A * 60000
    flow_B.append(flow)
    T_hot.append(Th)
    T_cold.append(Tc)
    print(f"{H:5d} {Re:7.0f} {flow:9.3f} {Th:7.1f} {Tc:7.1f}")


# ---------------- Graphs ----------------
def new_graph(ylabel, title):
    plt.figure(figsize=(8, 5))
    plt.xlabel("Elevation difference, H (m)")
    plt.ylabel(ylabel)
    plt.title(title)
    plt.grid(True, alpha=0.3)


def save_graph(filename):
    plt.ylim(bottom=0)
    plt.tight_layout()
    plt.savefig(filename, dpi=200)
    plt.close()


new_graph("Flow rate (LPM)", "Flow rate vs height (water at 30 C)")
plt.plot(heights, flow_A, "o-")
save_graph("graph1_flow.png")

new_graph("Reynolds number", "Reynolds number vs height (water at 30 C)")
plt.plot(heights, Re_A, "o-")
save_graph("graph2_reynolds.png")

new_graph("Temperature rise (C)", "Heater temperature rise vs height (water at 30 C)")
plt.plot(heights, dT_A, "o-")
save_graph("graph3_temperature_rise.png")

new_graph("Flow rate (LPM)", "Effect of the cooler on flow rate")
plt.plot(heights, flow_A, "o-", label="Part A: fixed 30 C")
plt.plot(heights, flow_B, "s-", label="Part B: with cooler")
plt.legend()
save_graph("graph4_flow_with_cooler.png")

new_graph("Temperature (C)", "Loop temperatures with cooler")
plt.plot(heights, T_hot, "o-", label="Hot leg")
plt.plot(heights, T_cold, "s-", label="Cold leg")
plt.legend()
save_graph("graph5_loop_temperatures.png")
