// This file is part of ssw_rs_simactuators.
//
// Developed for the Vera C. Rubin Observatory Telescope and Site Systems.
// This product includes software developed by the LSST Project
// (https://www.lsst.org).
// See the COPYRIGHT file at the top-level directory of this distribution
// for details of code ownership.
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program. If not, see <https://www.gnu.org/licenses/>.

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
