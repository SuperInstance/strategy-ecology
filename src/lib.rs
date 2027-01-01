//! # Strategy Ecology
//!
//! Models strategy species ecology in ternary agent populations.
//! Five strategy species follow competitive Lotka-Volterra dynamics. With the
//! default coefficients, which are chosen rather than measured, all five coexist.
//!
//! ## Species
//! - [`Species::Explorer`] — high entropy, weak signal generalist
//! - [`Species::Diplomat`] — adaptive mirror strategist
//! - [`Species::Marksman`] — low entropy, high precision specialist
//! - [`Species::Climber`] — gradient-following local optimizer
//! - [`Species::Prospector`] — sparse reward, max diversity seeker

#![allow(clippy::needless_range_loop)] // the matrix maths reads better indexed

#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;

mod ecology;
mod population;
mod species;
mod transfer;

pub use ecology::{EcologicalResilience, KeystoneEnvironment, LotkaVolterra};
pub use population::Population;
pub use species::Species;
pub use transfer::{CrossDomainTransfer, Domain, TransferResult};
