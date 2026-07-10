import gurobipy as gp
from gurobipy import GRB
import pandas as pd
from pathlib import Path

data_path = Path(__file__).resolve().parent.parent / "data"

# --- Load raw data ---
plants_df = pd.read_csv(data_path / "plants.csv")
products_df = pd.read_csv(data_path / "products.csv")
regions_df = pd.read_csv(data_path / "regions.csv")
demand_df = pd.read_csv(data_path / "demand.csv")
product_fixed_df = pd.read_csv(data_path / "product_fixed_costs.csv")
variable_costs_df = pd.read_csv(data_path / "variable_costs.csv")
transport_df = pd.read_csv(data_path / "transport_costs.csv")
tariffs_df = pd.read_csv(data_path / "tariffs.csv")
params_df = pd.read_csv(data_path / "parameters.csv")

# --- Index mappings (string ID -> integer 1-based index) ---
plant_ids = list(plants_df["plant_id"])      # ["Chile", "Espana", "China", "Corea", "Japon", "Mexico"]
product_ids = list(products_df["product_id"])  # ["Fertilexum", "Beautylexquim", "Healthmixerium"]
region_ids = list(regions_df["region_id"])     # ["America_Latina", "Europa", "Asia_01", ...]

plant_map = {pid: i + 1 for i, pid in enumerate(plant_ids)}
product_map = {pid: p + 1 for p, pid in enumerate(product_ids)}
region_map = {rid: r + 1 for r, rid in enumerate(region_ids)}

# --- Sets ---
I = set(range(1, len(plant_ids) + 1))    # Plants  # noqa: E741
P = set(range(1, len(product_ids) + 1))  # Products
R = set(range(1, len(region_ids) + 1))   # Regions

# --- Scalar parameters ---
alpha = float(
    params_df.loc[params_df["parameter"].str.startswith("alpha"), "value_decimal"].iloc[0]
)  # Fraction of plant fixed cost saved when closed (0.8)
beta = float(
    params_df.loc[params_df["parameter"].str.startswith("beta"), "value_decimal"].iloc[0]
)  # Fraction of product-line fixed cost saved when closed (0.3)

# K[i]: plant capacity (million kg)
K = {}
for _, row in plants_df.iterrows():
    K[plant_map[row["plant_id"]]] = row["capacity_million_kg"]

# F[i]: plant annual fixed cost (million USD)
F = {}
for _, row in plants_df.iterrows():
    F[plant_map[row["plant_id"]]] = row["plant_fixed_cost_million_usd"]

# plant_region[i]: region ID of plant i (used to compute L)
plant_region = {}
for _, row in plants_df.iterrows():
    plant_region[plant_map[row["plant_id"]]] = row["plant_region_id"]

# D[p, r]: demand of product p in region r (million kg)
D = {}
for _, row in demand_df.iterrows():
    D[product_map[row["product_id"]], region_map[row["region_id"]]] = row["demand_million_kg"]

# G[i, p]: product-line fixed cost in plant i for product p (million USD)
G = {}
for _, row in product_fixed_df.iterrows():
    G[plant_map[row["plant_id"]], product_map[row["product_id"]]] = row[
        "product_fixed_cost_million_usd"
    ]

# MP[i, p]: raw material unit cost (USD/kg)
# CP[i, p]: production unit cost (USD/kg)
MP = {}
CP = {}
for _, row in variable_costs_df.iterrows():
    key = (plant_map[row["plant_id"]], product_map[row["product_id"]])
    MP[key] = row["raw_material_cost_usd_per_kg"]
    CP[key] = row["production_cost_usd_per_kg"]

# Tc[i, r]: transport unit cost from plant i to region r (USD/kg)
Tc = {}
for _, row in transport_df.iterrows():
    Tc[plant_map[row["plant_id"]], region_map[row["region_id"]]] = row[
        "transport_cost_usd_per_kg"
    ]

# tau_base[r]: tariff rate in region r (decimal)
tau_base = {}
for _, row in tariffs_df.iterrows():
    tau_base[region_map[row["region_id"]]] = row["tariff_rate_decimal"]

# tau_zero[r]: no-tariff scenario
tau_zero = {r: 0.0 for r in R}

# L[i, r]: 1 if plant i is local (same region) to region r, 0 otherwise
L = {}
for i in I:
    for r in R:
        L[i, r] = 1 if plant_region[i] == region_ids[r - 1] else 0

# M_ip[i, p]: tight big-M for product-line activation constraint
# M_ip = min(K_i, total demand for product p) — tighter than using K_i alone
M_ip = {}
for i in I:
    for p in P:
        M_ip[i, p] = min(K[i], sum(D[p, r] for r in R))


def solve(tau, scenario_name):
    # C[i, p, r]: full unit cost of producing p in plant i and shipping to region r (USD/kg)
    # C_{ipr} = (MP_{ip} + CP_{ip} + T_{ir}) * [1 + (1 - L_{ir}) * tau_r]
    C = {}
    for i in I:
        for p in P:
            for r in R:
                C[i, p, r] = (MP[i, p] + CP[i, p] + Tc[i, r]) * (
                    1 + (1 - L[i, r]) * tau[r]
                )

    model = gp.Model(f"Seaweedexim_{scenario_name}")

    # Decision variables
    x = model.addVars(I, P, R, vtype=GRB.CONTINUOUS, lb=0.0, name="x")  # flow (M kg)
    y = model.addVars(I, vtype=GRB.BINARY, name="y")                     # plant open/close
    z = model.addVars(I, P, vtype=GRB.BINARY, name="z")                  # product line active

    # Objective: min Z = CFP + CFProd + CVT
    # CFP   = sum_i [(1-alpha)*F_i + alpha*F_i*y_i]
    # CFProd = sum_{i,p} [(1-beta)*G_{ip} + beta*G_{ip}*z_{ip}]
    # CVT   = sum_{i,p,r} C_{ipr} * x_{ipr}
    model.setObjective(
        gp.quicksum((1 - alpha) * F[i] + alpha * F[i] * y[i] for i in I)
        + gp.quicksum(
            (1 - beta) * G[i, p] + beta * G[i, p] * z[i, p] for i in I for p in P
        )
        + gp.quicksum(C[i, p, r] * x[i, p, r] for i in I for p in P for r in R),
        sense=GRB.MINIMIZE,
    )

    # (1) Demand satisfaction: all demand must be met exactly
    model.addConstrs(
        (gp.quicksum(x[i, p, r] for i in I) == D[p, r] for p in P for r in R),
        name="demand",
    )

    # (2) Plant capacity and opening logic: closed plant produces nothing
    model.addConstrs(
        (
            gp.quicksum(x[i, p, r] for p in P for r in R) <= K[i] * y[i]
            for i in I
        ),
        name="capacity",
    )

    # (3) Product-line activation: no production without active line
    model.addConstrs(
        (gp.quicksum(x[i, p, r] for r in R) <= M_ip[i, p] * z[i, p] for i in I for p in P),
        name="product_line",
    )

    # (4) Consistency: no product line can exist without the plant
    model.addConstrs(
        (z[i, p] <= y[i] for i in I for p in P),
        name="consistency",
    )

    model.optimize()

    if model.status == GRB.OPTIMAL:
        obj = model.objVal
        cfp = sum((1 - alpha) * F[i] + alpha * F[i] * y[i].X for i in I)
        cfprod = sum(
            (1 - beta) * G[i, p] + beta * G[i, p] * z[i, p].X for i in I for p in P
        )
        cvt = sum(C[i, p, r] * x[i, p, r].X for i in I for p in P for r in R)

        print(f"\n{'='*60}")
        print(f"Escenario: {scenario_name}")
        print(f"{'='*60}")
        print(f"Costo total óptimo:                  {obj:>10.4f}  M USD")
        print(f"  CFP   (costos fijos de planta):    {cfp:>10.4f}  M USD")
        print(f"  CFProd (costos fijos de producto): {cfprod:>10.4f}  M USD")
        print(f"  CVT   (costos variables totales):  {cvt:>10.4f}  M USD")

        print(f"\n{'─'*60}")
        print("Estado de plantas:")
        for i in sorted(I):
            estado = "ABIERTA" if y[i].X > 0.5 else "CERRADA"
            used = sum(x[i, p, r].X for p in P for r in R)
            print(
                f"  {plant_ids[i-1]:10s}: {estado:<8s}  "
                f"uso {used:5.2f} / {K[i]:.0f} M kg  "
                f"({used/K[i]*100:5.1f}%)"
            )

        print(f"\n{'─'*60}")
        print("Líneas producto-planta (z=1):")
        for i in sorted(I):
            for p in sorted(P):
                if z[i, p].X > 0.5:
                    vol = sum(x[i, p, r].X for r in R)
                    print(
                        f"  {plant_ids[i-1]:10s} - {product_ids[p-1]:15s}: {vol:6.2f} M kg"
                    )

        print(f"\n{'─'*60}")
        print("Flujos de despacho (x > 0):")
        for i in sorted(I):
            for p in sorted(P):
                for r in sorted(R):
                    if x[i, p, r].X > 1e-6:
                        print(
                            f"  {plant_ids[i-1]:10s} -> {region_ids[r-1]:20s}"
                            f" | {product_ids[p-1]:15s}: {x[i, p, r].X:6.2f} M kg"
                        )

        y_vals = {i: y[i].X for i in I}
        z_vals = {(i, p): z[i, p].X for i in I for p in P}
        return obj, y_vals, z_vals

    elif model.status == GRB.INFEASIBLE:
        print(f"\nEscenario {scenario_name}: INFACTIBLE")
        model.computeIIS()
        model.write(f"infeasible_{scenario_name}.ilp")
        return None, None, None
    else:
        print(f"\nEscenario {scenario_name}: estado {model.status}")
        return None, None, None


# --- Escenario base (con aranceles) ---
obj_base, y_base, z_base = solve(tau_base, "Base (con aranceles)")

# --- Escenario sin aranceles ---
obj_zero, y_zero, z_zero = solve(tau_zero, "Sin aranceles")

# --- Comparación de escenarios ---
if obj_base is not None and obj_zero is not None:
    print(f"\n{'='*60}")
    print("Comparación de escenarios")
    print(f"{'='*60}")
    print(f"  Costo base (con aranceles):   {obj_base:>10.4f} M USD")
    print(f"  Costo sin aranceles:          {obj_zero:>10.4f} M USD")
    delta = obj_base - obj_zero
    print(f"  Ahorro al eliminar aranceles: {delta:>10.4f} M USD ({delta/obj_base*100:.2f}%)")

    plants_open_base = [plant_ids[i - 1] for i in sorted(I) if y_base[i] > 0.5]
    plants_open_zero = [plant_ids[i - 1] for i in sorted(I) if y_zero[i] > 0.5]
    print(f"\n  Plantas abiertas (base):      {', '.join(plants_open_base)}")
    print(f"  Plantas abiertas (sin aranc): {', '.join(plants_open_zero)}")

    n_lines_base = sum(1 for (i, p) in z_base if z_base[i, p] > 0.5)
    n_lines_zero = sum(1 for (i, p) in z_zero if z_zero[i, p] > 0.5)
    print(f"\n  Líneas activas (base):        {n_lines_base}")
    print(f"  Líneas activas (sin aranc):   {n_lines_zero}")

    changed = plants_open_base != plants_open_zero or n_lines_base != n_lines_zero
    print(f"\n  ¿Cambia la red óptima?        {'SÍ' if changed else 'NO'}")
