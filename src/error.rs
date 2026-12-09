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

//! Errors returned by this crate.

use std::fmt;

/// Errors returned when configuring an actuator or planning motion.
#[derive(Debug, Clone, PartialEq)]
pub enum SimError {
    /// The axis limits cannot be used (non-positive velocity, min >= max, ...).
    InvalidLimits(String),
    /// A position outside `[min_position, max_position]`.
    PositionOutOfRange {
        /// The offending position.
        position: f64,
        /// The minimum position limit.
        min: f64,
        /// The maximum position limit.
        max: f64,
    },
    /// A target velocity whose magnitude is not smaller than `max_velocity`:
    /// the axis could never catch up with it.
    VelocityOutOfRange {
        /// The offending target velocity.
        velocity: f64,
        /// The maximum velocity limit.
        max: f64,
    },
    /// Reaching the target would take the axis outside its position limits
    /// (e.g. it is moving too fast towards a limit to stop in time).
    PathOutOfRange { min: f64, max: f64 },
}

impl fmt::Display for SimError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SimError::InvalidLimits(msg) => write!(f, "invalid limits: {msg}"),
            SimError::PositionOutOfRange { position, min, max } => {
                write!(f, "position {position} outside range [{min}, {max}]")
            }
            SimError::VelocityOutOfRange { velocity, max } => {
                write!(f, "|velocity| {velocity} must be smaller than {max}")
            }
            SimError::PathOutOfRange { min, max } => write!(
                f,
                "path to the target would reach positions [{min}, {max}], outside the limits"
            ),
        }
    }
}

impl std::error::Error for SimError {}

/// Errors returned when creating a [`crate::path::Path`] object.
#[derive(Debug, Clone, PartialEq)]
pub enum PathError {
    /// Input segments are empty.
    EmptySegments,
    /// Input segments and kinds vectors have different sizes.
    InconsistentInputSizes {
        /// Size of the input segments vector.
        segments_len: usize,
        /// Size of the input kinds vector.
        kinds_len: usize,
    },
}

impl fmt::Display for PathError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            PathError::EmptySegments => write!(f, "Input segments vector cannot be empty."),
            PathError::InconsistentInputSizes {
                segments_len,
                kinds_len,
            } => write!(
                f,
                "Input segments vector size ({segments_len}) is different from the kinds vector ({kinds_len})."
            ),
        }
    }
}

impl std::error::Error for PathError {}
