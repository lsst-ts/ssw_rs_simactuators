//! Generic simulator for a single axis / actuator (mount axes, dome,
//! mirror support actuators, ...).
//!
//! An axis has position limits, a maximum velocity, a maximum acceleration
//! and a constant jerk. It follows position/velocity/time ([`Pvt`]) demands
//! with jerk-limited motion; see [`path::slew`] for the algorithm.

pub mod error;
pub mod limits;
pub mod noise;
pub mod path;
pub mod sim_actuator;

pub use error::SimError;
pub use limits::{AxisLimits, Limit};
pub use path::{Kind, Path, PathSegment, Pvt};
pub use sim_actuator::SimActuator;
