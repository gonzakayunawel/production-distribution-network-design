# Production–Distribution Network Design under Tariff Scenarios

Mixed-integer linear programming (MILP) model for the strategic redesign of a global
production and distribution network. The model decides which plants to keep open,
which plant–product lines to operate, and how to allocate production flows to demand
regions, minimizing total cost (plant fixed costs, product-line fixed costs, and
variable production/transport/tariff costs). Two scenarios are solved and compared:
the current tariff regime and a tariff-free counterfactual.

## Problem setting

A multinational company (case study: *Seaweedexim*) operates six plants — Chile,
Spain, China, South Korea, Japan, and Mexico — producing three seaweed-derived
products (Fertilexum, Beautylexquim, Healthmixerium) for six demand regions.
Imports into a region pay an ad-valorem tariff unless supplied by the local plant.
Closing a plant recovers 80% of its fixed cost; closing a product line recovers 30%
of its line fixed cost.

## Model

- **Decision variables**: shipment flows `x[i,p,r]` (continuous, million kg),
  plant open/close `y[i]` (binary), product-line activation `z[i,p]` (binary).
- **Objective**: minimize plant fixed costs + product-line fixed costs + variable
  costs, where the delivered unit cost is
  `(raw material + production + transport) × (1 + (1 − local) × tariff)`.
- **Constraints**: exact demand satisfaction, plant capacity linked to `y`,
  product-line big-M activation (tightened with `min(capacity, product demand)`),
  and `z[i,p] ≤ y[i]` consistency.

Key result: under the current tariff regime the optimal network closes the Mexico
plant (highest variable costs in all three products, home region protected by only
a 5.5% tariff); removing tariffs additionally closes Spain, whose survival depends
on the 46.4% European tariff.

## Repository structure

```
├── models/
│   └── network_design.py                    # MILP model, both scenarios + comparison
├── data/                                    # All model inputs as CSV
│   ├── plants.csv                           # Capacities, fixed costs, home regions
│   ├── products.csv / regions.csv           # Index sets
│   ├── demand.csv                           # Demand per product and region
│   ├── product_fixed_costs.csv              # Line fixed costs per plant–product
│   ├── variable_costs.csv                   # Raw material + production unit costs
│   ├── transport_costs.csv                  # Unit transport cost plant → region
│   ├── tariffs.csv                          # Ad-valorem tariff per region
│   ├── parameters.csv                       # α (plant) and β (line) cost-saving rates
│   ├── unit_costs.csv                       # Precomputed delivered unit costs (reference)
│   └── current_production.csv               # Baseline production (reference)
└── docs/                                    # Case statement, report, and LaTeX sources
```

## Reproducing the analysis

Requires Python ≥ 3.11 and a [Gurobi license](https://www.gurobi.com/academia/academic-program-and-licenses/)
(a free academic license suffices; the model has ~120 variables and solves in under a second).

With [uv](https://docs.astral.sh/uv/):

```bash
uv sync
uv run python models/network_design.py
```

Or with pip:

```bash
python -m venv .venv && source .venv/bin/activate
pip install gurobipy pandas
python models/network_design.py
```

The script prints, for each scenario, the optimal cost breakdown, plant open/close
status with utilization, active product lines, all nonzero shipment flows, and a
final cross-scenario comparison.

## Results summary

| Scenario | Total cost (M USD) | Plants open |
|---|---|---|
| Current tariffs | 2,616.09 | Chile, Spain, China, Korea, Japan |
| No tariffs | 2,398.38 | Chile, China, Korea, Japan |

Eliminating tariffs saves 217.7 M USD (8.3%) and restructures the network.

## Authors

- Nadia Yasic — [n.yasicdelgado@uandresbello.edu](mailto:n.yasicdelgado@uandresbello.edu)
- Mirko Mol — [m.molmorales@uandresbello.edu](mailto:m.molmorales@uandresbello.edu)
- Gonzalo Cayunao-Erices — [g.cayunaoerices@uandresbello.edu](mailto:g.cayunaoerices@uandresbello.edu)

Universidad Andrés Bello, Santiago, Chile.
