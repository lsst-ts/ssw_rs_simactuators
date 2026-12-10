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

//! Kinematic and position limits of an axis.

use serde::{Deserialize, Serialize};

use crate::error::SimError;

/// Tolerance on how close we are to the limit.
pub const POSITION_POLERANCE: f64 = 1e-9;

/// One of the two position limits of an axis.
#[derive(Serialize, Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
pub enum Limit {
    /// The lower limit, [`AxisLimits::min_position`].
    Min,
    /// The upper limit, [`AxisLimits::max_position`].
    Max,
}

/// Kinematic limits of an axis.
///
/// Motion is planned with a *constant jerk magnitude* (`jerk`), so the
/// acceleration ramps linearly up to at most `max_acceleration`, and the
/// velocity never exceeds `max_velocity`.
#[derive(Serialize, Deserialize, Default, Clone, Copy, Debug, PartialEq)]
pub struct AxisLimits {
    /// Lowest position the axis may reach.
    pub min_position: f64,
    /// Highest position the axis may reach.
    pub max_position: f64,
    /// Maximum velocity magnitude (position units per second).
    pub max_velocity: f64,
    /// Maximum acceleration magnitude (position units per second²).
    pub max_acceleration: f64,
    /// Jerk magnitude used for every change of acceleration (position
    /// units per second³).
    pub jerk: f64,
}

impl AxisLimits {
    /// Return a copy with a different minimum position.
    ///
    /// # Arguments
    ///
    /// * `position` - The new [`Self::min_position`].
    pub fn with_min_position(mut self, position: f64) -> Self {
        self.min_position = position;
        self
    }

    /// Return a copy with a different maximum position.
    ///
    /// # Arguments
    ///
    /// * `position` - The new [`Self::max_position`].
    pub fn with_max_position(mut self, position: f64) -> Self {
        self.max_position = position;
        self
    }

    /// Return a copy with a different maximum velocity.
    ///
    /// # Arguments
    ///
    /// * `max_velocity` - The new [`Self::max_velocity`]; only its magnitude
    ///   is used, so the sign does not matter.
    pub fn with_max_velocity(mut self, max_velocity: f64) -> Self {
        self.max_velocity = max_velocity.abs();
        self
    }

    /// Return a copy with a different maximum acceleration.
    ///
    /// # Arguments
    ///
    /// * `max_acceleration` - The new [`Self::max_acceleration`]; only its
    ///   magnitude is used, so the sign does not matter.
    pub fn with_max_acceleration(mut self, max_acceleration: f64) -> Self {
        self.max_acceleration = max_acceleration.abs();
        self
    }

    /// Return a copy with a different jerk.
    ///
    /// # Arguments
    ///
    /// * `jerk` - The new [`Self::jerk`]; only its magnitude is used, so the
    ///   sign does not matter.
    pub fn with_jerk(mut self, jerk: f64) -> Self {
        self.jerk = jerk.abs();
        self
    }

    /// Check that the limits can be used to plan motion.
    ///
    /// # Errors
    ///
    /// [`SimError::InvalidLimits`] if any limit is not finite, if
    /// `min_position >= max_position`, or if `max_velocity`,
    /// `max_acceleration` or `jerk` is not positive.
    pub fn validate(&self) -> Result<(), SimError> {
        let finite = [
            self.min_position,
            self.max_position,
            self.max_velocity,
            self.max_acceleration,
            self.jerk,
        ]
        .iter()
        .all(|x| x.is_finite());
        if !finite {
            return Err(SimError::InvalidLimits("all limits must be finite".into()));
        }
        if self.min_position >= self.max_position {
            return Err(SimError::InvalidLimits(format!(
                "min_position ({}) must be smaller than max_position ({})",
                self.min_position, self.max_position
            )));
        }
        for (name, value) in [
            ("max_velocity", self.max_velocity),
            ("max_acceleration", self.max_acceleration),
            ("jerk", self.jerk),
        ] {
            if value <= 0.0 {
                return Err(SimError::InvalidLimits(format!(
                    "{name} must be positive, got {value}"
                )));
            }
        }
        Ok(())
    }

    /// Whether `position` is within `[min_position, max_position]`
    /// (inclusive, no tolerance).
    ///
    /// # Arguments
    ///
    /// * `position` - The position to check.
    pub fn position_in_range(&self, position: f64) -> bool {
        (self.min_position..=self.max_position).contains(&position)
    }

    /// Absolute tolerance used when comparing positions with the limits.
    ///
    /// It scales with the magnitude of the limits, to allow for rounding
    /// errors in positions computed from them.
    pub(crate) fn position_tolerance(&self) -> f64 {
        POSITION_POLERANCE * (1.0 + self.max_position.abs().max(self.min_position.abs()))
    }

    /// Which limit `position` is at (or past), if any, like a limit switch.
    ///
    /// A position within a small tolerance of a limit (about [`POSITION_POLERANCE`] relative
    /// to the magnitude of the limits) counts as being at it.
    ///
    /// # Arguments
    ///
    /// * `position` - The position to check.
    pub fn limit_at(&self, position: f64) -> Option<Limit> {
        let tol = self.position_tolerance();
        if position >= self.max_position - tol {
            Some(Limit::Max)
        } else if position <= self.min_position + tol {
            Some(Limit::Min)
        } else {
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constructors() {
        let limits = AxisLimits::default()
            .with_max_position(10.0)
            .with_min_position(-10.0)
            .with_max_velocity(1.0)
            .with_max_acceleration(0.5)
            .with_jerk(0.1);

        assert_eq!(limits.max_position, 10.0);
        assert_eq!(limits.min_position, -10.0);
        assert_eq!(limits.max_velocity, 1.0);
        assert_eq!(limits.max_acceleration, 0.5);
        assert_eq!(limits.jerk, 0.1);
        assert!(limits.validate().is_ok());
    }

    #[test]
    fn negative_values_are_made_positive() {
        let limits = AxisLimits::default()
            .with_max_velocity(-1.0)
            .with_max_acceleration(-2.0)
            .with_jerk(-3.0);

        assert_eq!(limits.max_velocity, 1.0);
        assert_eq!(limits.max_acceleration, 2.0);
        assert_eq!(limits.jerk, 3.0);
    }

    #[test]
    fn limit_at() {
        let limits = AxisLimits::default()
            .with_min_position(15.0)
            .with_max_position(90.0);
        assert_eq!(limits.limit_at(90.0), Some(Limit::Max));
        assert_eq!(limits.limit_at(91.0), Some(Limit::Max));
        assert_eq!(limits.limit_at(15.0), Some(Limit::Min));
        assert_eq!(limits.limit_at(14.0), Some(Limit::Min));
        assert_eq!(limits.limit_at(89.999), None);
        assert_eq!(limits.limit_at(50.0), None);
    }

    #[test]
    fn default_is_invalid() {
        assert!(AxisLimits::default().validate().is_err());
    }

    #[test]
    fn from_json() {
        let limits: AxisLimits = serde_json::from_str(
            r#"{"max_position": 10.0, "min_position": -10.0, "max_velocity": 1.0, "max_acceleration": 0.5, "jerk": 0.1}"#,
        )
        .unwrap();
        assert_eq!(limits.max_position, 10.0);
        assert_eq!(limits.min_position, -10.0);
        assert!(limits.validate().is_ok());
    }
}
