# Strategy Ecology

**Strategy Ecology** models five strategy species (Explorer, Diplomat, Marksman, Climber, Prospector) competing for shared resources with Lotka-Volterra equations, treating agent strategies as biological species.

The coefficients are chosen for illustration. They are not measured from real agents.

## Why It Matters

When agents compete using different strategies, their population ratios change over time. A model lets you ask which strategies survive a shock, and what happens when the environment changes.

## How It Works

Each species follows competitive Lotka-Volterra dynamics:

```text
dN_i/dt = r_i · N_i · (1 − Σ_j α_ij · N_j / K_i)
```

`K_i` is the species' share of the total resources (`capacity`, 100 by default): 30, 25, 20, 22 and 18. `α_ij` is how hard species `j` presses on species `i`: 1 on the diagonal, 0.2 to 0.35 elsewhere. There is no predation: every pair competes.

Time-stepping is explicit Euler. A step large enough to wipe out a living species is refused. An equilibrium is returned only when the simulation has come to rest. Stability is checked from the eigenvalues of the Jacobian (Routh-Hurwitz).

With the default matrix all five species coexist, and they recover from any perturbation that leaves each of them alive. So the resilience index is 1.0 there.

## Install

```toml
[dependencies]
strategy-ecology = "0.2.0"
```

## Quick Start

```rust
use strategy_ecology::{LotkaVolterra, Population, Species};

let lv = LotkaVolterra::default();
let start = Population::default(); // 20 of each, 100 in all

let rest = lv.compute_equilibrium_default(&start).expect("came to rest");
for &s in Species::all() {
    println!("{s}: {:.1}", rest.count(s));
}
assert!(lv.is_stable(&rest));
```

## API

| Type | What it does |
|------|--------------|
| `LotkaVolterra` | `step`, `simulate`, `compute_equilibrium`, `is_stable` |
| `Population` | counts, entropy, Simpson index, perturbation |
| `Species` | growth rate and carrying-capacity share |
| `EcologicalResilience` | survival after ten fixed shocks |
| `KeystoneEnvironment` | species lost when an environment is taken away |
| `CrossDomainTransfer` | change in mean fitness between weighted domains |

Calls that cannot give an answer (bad input, no rest point) return `None`.

## References

1. Lotka, A. J. (1925). *Elements of Physical Biology*. Williams & Wilkins.
2. Volterra, V. (1926). "Variazioni e fluttuazioni del numero d'individui in specie animali conviventi." *Memorie della R. Accademia dei Lincei*.
3. Nowak, M. A. (2006). *Evolutionary Dynamics: Exploring the Equations of Life*. Harvard University Press.

## License

MIT
