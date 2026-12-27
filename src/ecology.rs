//! Lotka-Volterra dynamics, ecological resilience, and keystone environment analysis.

use crate::population::Population;
use crate::species::Species;

/// Competitive Lotka-Volterra model for five strategy species.
///
/// Implements the multi-species competitive LV system:
/// dN_i/dt = r_i * N_i * (1 - Σ_j α_ij * N_j / K_i)
///
/// where r_i is the growth rate, K_i is the carrying capacity,
/// and α_ij is the interaction coefficient from species j on species i.
#[derive(Debug, Clone)]
pub struct LotkaVolterra {
    /// 5×5 interaction matrix. α[i][j] is the effect of species j on species i.
    alpha: [[f64; 5]; 5],
    /// Total resources: species i has carrying capacity
    /// `capacity * Species::carrying_capacity(i)`, in the units of the counts.
    capacity: f64,
}

impl LotkaVolterra {
    /// Creates a new LV model with the given interaction matrix.
    pub fn new(alpha: [[f64; 5]; 5]) -> Self {
        Self {
            alpha,
            capacity: Self::DEFAULT_CAPACITY,
        }
    }

    /// Total resources used by [`Self::new`], matching `Population::default()`.
    pub const DEFAULT_CAPACITY: f64 = 100.0;

    /// Most steps one simulation will run.
    pub const MAX_STEPS: usize = 10_000_000;

    /// Sets the total resources shared out by the carrying capacities.
    /// `None` unless finite and above zero.
    pub fn with_capacity(mut self, capacity: f64) -> Option<Self> {
        (capacity.is_finite() && capacity > 0.0).then(|| {
            self.capacity = capacity;
            self
        })
    }

    fn carrying(&self, i: usize) -> f64 {
        self.capacity * Species::all()[i].carrying_capacity()
    }

    /// Counts below this are treated as extinct.
    fn floor(&self) -> f64 {
        self.capacity * 1e-5
    }

    /// Returns the default interaction matrix derived from ecological analysis.
    ///
    /// Diagonal entries are 1.0 (self-competition). Off-diagonal entries
    /// represent inter-species competition coefficients, all < 1.0,
    /// ensuring stable coexistence is possible.
    pub fn default_interaction_matrix() -> Self {
        let alpha = [
            // E     D     M     C     P    (effect on row species from column species)
            [1.00, 0.30, 0.20, 0.25, 0.35], // Explorer
            [0.35, 1.00, 0.25, 0.20, 0.30], // Diplomat
            [0.20, 0.25, 1.00, 0.30, 0.20], // Marksman
            [0.25, 0.20, 0.35, 1.00, 0.25], // Climber
            [0.30, 0.35, 0.20, 0.25, 1.00], // Prospector
        ];
        Self::new(alpha)
    }

    /// Returns a reference to the interaction matrix.
    pub fn interaction_matrix(&self) -> &[[f64; 5]; 5] {
        &self.alpha
    }

    /// Computes the growth rate (dN/dt) for each species given the current population.
    pub fn growth_rates(&self, pop: &Population) -> [f64; 5] {
        let counts = pop.counts();
        let mut rates = [0.0; 5];
        for i in 0..5 {
            let r = Species::all()[i].growth_rate();
            let k = self.carrying(i);
            let n_i = counts[i];
            let competition: f64 = (0..5).map(|j| self.alpha[i][j] * counts[j]).sum();
            rates[i] = r * n_i * (1.0 - competition / k);
        }
        rates
    }

    /// Simulates one time step using Euler integration.
    ///
    /// `None` if `dt` is not finite and above zero, a value overflows, or the
    /// step is too large for the dynamics (it would take a living species to
    /// zero or below, which the continuous model cannot do).
    pub fn step(&self, pop: &Population, dt: f64) -> Option<Population> {
        if !(dt.is_finite() && dt > 0.0) {
            return None;
        }
        let rates = self.growth_rates(pop);
        let counts = pop.counts();
        let new_counts: [f64; 5] = std::array::from_fn(|i| counts[i] + rates[i] * dt);
        if (0..5).any(|i| counts[i] > self.floor() && new_counts[i] <= 0.0) {
            return None;
        }
        // Tiny remainders may round below zero.
        Population::new(new_counts.map(|n| if n < 0.0 { 0.0 } else { n }))
    }

    /// Simulates the population forward by `steps` iterations.
    ///
    /// `None` if any step fails (see [`Self::step`]) or `steps` is above
    /// [`Self::MAX_STEPS`].
    pub fn simulate(&self, pop: &Population, dt: f64, steps: usize) -> Option<Population> {
        if steps > Self::MAX_STEPS {
            return None;
        }
        let mut current = pop.clone();
        for _ in 0..steps {
            current = self.step(&current, dt)?;
        }
        Some(current)
    }

    /// True when every living species has `|dN/dt| < tolerance` and no nearly
    /// extinct one is still growing.
    fn at_rest(&self, pop: &Population, tolerance: f64) -> bool {
        let rates = self.growth_rates(pop);
        (0..5).all(|i| {
            if pop.counts()[i] >= self.floor() {
                rates[i].abs() < tolerance
            } else {
                rates[i] <= 0.0
            }
        })
    }

    /// Runs the simulation until it comes to rest, then sets counts below the
    /// extinction floor (capacity × 1e-5) to zero.
    ///
    /// `None` if it has not come to rest within `max_iter` steps (at most
    /// [`Self::MAX_STEPS`]) or a step fails.
    pub fn compute_equilibrium(
        &self,
        pop: &Population,
        dt: f64,
        max_iter: usize,
        tolerance: f64,
    ) -> Option<Population> {
        let mut current = pop.clone();
        for _ in 0..max_iter.min(Self::MAX_STEPS) {
            current = self.step(&current, dt)?;
            if self.at_rest(&current, tolerance) {
                let floor = self.floor();
                return Population::new(current.counts().map(|n| if n < floor { 0.0 } else { n }));
            }
        }
        None
    }

    /// [`Self::compute_equilibrium`] with dt 0.01, up to 500,000 steps and
    /// tolerance capacity × 1e-7.
    pub fn compute_equilibrium_default(&self, pop: &Population) -> Option<Population> {
        self.compute_equilibrium(pop, 0.01, 500_000, self.capacity * 1e-7)
    }

    /// True if the point is an equilibrium with all five species present and
    /// is locally stable: every eigenvalue of the Jacobian there has a negative
    /// real part (Routh-Hurwitz test). False otherwise, including for
    /// equilibria where a species is extinct.
    pub fn is_stable(&self, equilibrium: &Population) -> bool {
        let n = equilibrium.counts();
        let rates = self.growth_rates(equilibrium);
        if !equilibrium.all_species_present()
            || !rates.iter().all(|r| r.abs() < self.capacity * 1e-5)
        {
            return false;
        }
        let jacobian: Matrix = std::array::from_fn(|i| {
            let r = Species::all()[i].growth_rate();
            std::array::from_fn(|j| -r * n[i] * self.alpha[i][j] / self.carrying(i))
        });
        routh_hurwitz(characteristic_polynomial(&jacobian))
    }
}

type Matrix = [[f64; 5]; 5];

/// Coefficients of det(λI − a), highest power first (Faddeev-LeVerrier).
fn characteristic_polynomial(a: &Matrix) -> [f64; 6] {
    let mut c = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    let mut m: Matrix = [[0.0; 5]; 5];
    for k in 1..=5 {
        for (i, row) in m.iter_mut().enumerate() {
            row[i] += c[k - 1];
        }
        m = std::array::from_fn(|i| {
            std::array::from_fn(|j| (0..5).map(|l| a[i][l] * m[l][j]).sum())
        });
        c[k] = -(0..5).map(|i| m[i][i]).sum::<f64>() / k as f64;
    }
    c
}

/// All roots in the left half plane: the first column of the Routh table is
/// positive. A zero or non-finite entry counts as not stable.
fn routh_hurwitz(c: [f64; 6]) -> bool {
    let mut upper = [c[0], c[2], c[4], 0.0];
    let mut lower = [c[1], c[3], c[5], 0.0];
    for _ in 0..5 {
        if !(lower[0] > 0.0 && lower[0].is_finite()) {
            return false;
        }
        let ratio = upper[0] / lower[0];
        let mut next = [0.0; 4];
        for j in 0..3 {
            next[j] = upper[j + 1] - ratio * lower[j + 1];
        }
        upper = lower;
        lower = next;
    }
    true
}

impl Default for LotkaVolterra {
    fn default() -> Self {
        Self::default_interaction_matrix()
    }
}

/// Measures ecological resilience: how well the population recovers from perturbations.
///
/// Resilience is the fraction of ten fixed perturbations after which all five
/// species are present at equilibrium. With the default matrix all five
/// coexist from any start where each is present, so expect 1.0 there.
pub struct EcologicalResilience;

impl EcologicalResilience {
    /// Fraction (0.0 to 1.0) of the fixed perturbations that all species
    /// survive; NaN if any of them cannot be computed.
    pub fn resilience_index(pop: &Population, lv: &LotkaVolterra) -> f64 {
        let mut survived = 0;
        for factors in PERTURBATIONS {
            match Self::test_perturbation(pop, lv, factors) {
                Some(true) => survived += 1,
                Some(false) => {}
                None => return f64::NAN,
            }
        }
        survived as f64 / PERTURBATIONS.len() as f64
    }

    fn equilibrium_after(
        pop: &Population,
        lv: &LotkaVolterra,
        factors: [f64; 5],
    ) -> Option<Population> {
        lv.compute_equilibrium_default(&pop.perturb(factors)?)
    }

    /// Whether all species survive a perturbation; `None` if not known.
    pub fn test_perturbation(
        pop: &Population,
        lv: &LotkaVolterra,
        factors: [f64; 5],
    ) -> Option<bool> {
        Self::equilibrium_after(pop, lv, factors).map(|eq| eq.all_species_present())
    }

    /// Number of species that survive a perturbation; `None` if not known.
    pub fn surviving_species(
        pop: &Population,
        lv: &LotkaVolterra,
        factors: [f64; 5],
    ) -> Option<usize> {
        Self::equilibrium_after(pop, lv, factors).map(|eq| eq.species_richness())
    }
}

/// Population multipliers used by [`EcologicalResilience::resilience_index`].
const PERTURBATIONS: [[f64; 5]; 10] = [
    [0.5, 0.5, 0.5, 0.5, 0.5],
    [0.1, 0.8, 0.8, 0.8, 0.8],
    [0.8, 0.1, 0.8, 0.8, 0.8],
    [0.8, 0.8, 0.1, 0.8, 0.8],
    [0.8, 0.8, 0.8, 0.1, 0.8],
    [0.8, 0.8, 0.8, 0.8, 0.1],
    [1.5, 0.3, 0.3, 1.5, 0.3],
    [0.3, 1.5, 0.3, 0.3, 1.5],
    [0.2, 0.2, 1.5, 1.5, 0.2],
    [0.5, 1.0, 0.5, 1.0, 0.5],
];

/// Identifies keystone environments: environments whose removal
/// disproportionately affects species survival.
///
/// An environment is modeled as a set of resource modifiers for each species.
/// Removing a keystone environment causes more species loss than expected.
#[derive(Debug, Clone)]
pub struct KeystoneEnvironment {
    /// Name of the environment.
    pub name: String,
    /// Resource multiplier for each species in this environment.
    pub modifiers: [f64; 5],
}

impl KeystoneEnvironment {
    /// Creates a new environment with the given name and species modifiers.
    pub fn new(name: impl Into<String>, modifiers: [f64; 5]) -> Self {
        Self {
            name: name.into(),
            modifiers,
        }
    }

    /// Creates the standard set of test environments.
    pub fn standard_environments() -> Vec<KeystoneEnvironment> {
        vec![
            Self::new("Rich", [1.5, 1.3, 1.2, 1.4, 1.1]),
            Self::new("Sparse", [0.5, 0.7, 0.8, 0.6, 0.9]),
            Self::new("Adversarial", [0.3, 0.4, 0.3, 0.3, 0.5]),
            Self::new("Cooperative", [1.2, 1.5, 1.0, 1.1, 1.3]),
            Self::new("Complex", [1.0, 0.8, 1.4, 0.9, 1.6]),
            Self::new("Uniform", [1.0, 1.0, 1.0, 1.0, 1.0]),
        ]
    }

    /// Applies this environment's modifiers to an interaction matrix.
    ///
    /// Returns a new LotkaVolterra with adjusted competition coefficients.
    pub fn apply_to(&self, lv: &LotkaVolterra) -> LotkaVolterra {
        let mut new_alpha = *lv.interaction_matrix();
        for i in 0..5 {
            for j in 0..5 {
                // Reduce competition when environment is favorable (high modifier)
                new_alpha[i][j] /= self.modifiers[i].max(0.1);
            }
        }
        LotkaVolterra {
            alpha: new_alpha,
            capacity: lv.capacity,
        }
    }

    /// Scores each environment by the species lost when it is taken away:
    /// richness at equilibrium with the average of all environments, minus
    /// richness with the average of the others (never below zero). Sorted,
    /// highest first.
    ///
    /// `None` with fewer than two environments, a negative or non-finite
    /// modifier, or an equilibrium that cannot be computed.
    pub fn identify_keystones(
        environments: &[KeystoneEnvironment],
        pop: &Population,
        lv: &LotkaVolterra,
    ) -> Option<Vec<(String, f64)>> {
        let valid =
            |e: &KeystoneEnvironment| e.modifiers.iter().all(|m| m.is_finite() && *m >= 0.0);
        if environments.len() < 2 || !environments.iter().all(valid) {
            return None;
        }
        let richness_without = |skip: Option<usize>| {
            let count = environments.len() - usize::from(skip.is_some());
            let average: [f64; 5] = std::array::from_fn(|i| {
                environments
                    .iter()
                    .enumerate()
                    .filter(|(n, _)| Some(*n) != skip)
                    .map(|(_, e)| e.modifiers[i] / count as f64)
                    .sum()
            });
            let env = KeystoneEnvironment::new("average", average);
            let eq = lv_equilibrium(&env.apply_to(lv), pop)?;
            Some(eq.species_richness() as f64)
        };
        let baseline = richness_without(None)?;
        let mut scores = Vec::with_capacity(environments.len());
        for (n, env) in environments.iter().enumerate() {
            let lost = baseline - richness_without(Some(n))?;
            scores.push((env.name.clone(), lost.max(0.0)));
        }
        scores.sort_by(|a, b| b.1.total_cmp(&a.1));
        Some(scores)
    }
}

fn lv_equilibrium(lv: &LotkaVolterra, pop: &Population) -> Option<Population> {
    lv.compute_equilibrium_default(pop)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Routh-Hurwitz against a plain method: integrate x' = Ax and see
    /// whether x dies away.
    #[test]
    fn routh_hurwitz_matches_integration() {
        let mut seed = 11u64;
        let mut random = move || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
        };
        let (mut stable, mut unstable) = (0, 0);
        for _ in 0..150 {
            let a: Matrix = std::array::from_fn(|i| {
                std::array::from_fn(|j| random() - if i == j { 0.9 } else { 0.0 })
            });
            // Power iteration on I + h·A: its growth rate is below 1 when stable.
            let h = 0.01;
            let mut x = [1.0, 0.7, -0.4, 0.3, -0.9];
            let mut log_growth = 0.0;
            for step in 0..60_000 {
                let next: [f64; 5] =
                    std::array::from_fn(|i| x[i] + h * (0..5).map(|j| a[i][j] * x[j]).sum::<f64>());
                let norm = next.iter().map(|v| v * v).sum::<f64>().sqrt();
                if step >= 30_000 {
                    log_growth += norm.ln();
                }
                x = next.map(|v| v / norm);
            }
            let rate = log_growth / (30_000.0 * h);
            if rate.abs() < 0.03 {
                continue; // too close to call numerically
            }
            let expected = rate < 0.0;
            assert_eq!(
                routh_hurwitz(characteristic_polynomial(&a)),
                expected,
                "{a:?} {rate}"
            );
            if expected {
                stable += 1;
            } else {
                unstable += 1;
            }
        }
        assert!(stable > 20 && unstable > 20, "{stable} {unstable}");
    }

    /// The simulated rest point against Gaussian elimination of αn = K.
    #[test]
    fn equilibrium_matches_linear_solve() {
        let lv = LotkaVolterra::default();
        let mut m: [[f64; 6]; 5] = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                if j < 5 {
                    lv.alpha[i][j]
                } else {
                    lv.carrying(i)
                }
            })
        });
        for col in 0..5 {
            for row in 0..5 {
                if row != col {
                    let f = m[row][col] / m[col][col];
                    for k in 0..6 {
                        m[row][k] -= f * m[col][k];
                    }
                }
            }
        }
        let eq = lv
            .compute_equilibrium_default(&Population::default())
            .unwrap();
        for (i, row) in m.iter().enumerate() {
            let exact = row[5] / row[i];
            assert!(exact > 0.0 && (eq.counts()[i] - exact).abs() < 1e-3, "{i}");
        }
    }
}
