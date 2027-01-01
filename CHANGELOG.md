# Changelog

## 0.2.0

- The default population no longer dies on the first step: carrying capacities are now shares of a total capacity (default 100).
- Equilibria are returned only when the simulation has come to rest; `is_stable` checks the Jacobian eigenvalues.
- Keystone scores now measure removing an environment.
- Transfer results compare mean fitness; before, a weak correlation was reported as `Positive`.
- Invalid input returns `None` or `false` instead of panicking. Breaking: most constructors and simulation calls return `Option`; `set_count` returns `bool`.
- The README described a different program and was rewritten.
