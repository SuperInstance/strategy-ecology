//! Regression tests for faults in 0.1.0.
use strategy_ecology::*;

#[test]
fn the_default_population_survives_one_step() {
    let lv = LotkaVolterra::default();
    let after = format!("{:?}", lv.simulate(&Population::default(), 0.01, 1));
    let debug_of_dead = "counts: [0.0, 0.0, 0.0, 0.0, 0.0]";
    assert!(!after.contains(debug_of_dead), "{after}");
}
