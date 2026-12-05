use serde::{Deserialize, Serialize};

use crate::error::SimError;

/// Kinematic limits of an axis.
///
/// Motion is planned with a *constant jerk magnitude* (`jerk`), so the
/// acceleration ramps linearly up to at most `max_acceleration`, and the
/// velocity never exceeds `max_velocity`.
#[derive(Serialize, Deserialize, Default, Clone, Copy, Debug, PartialEq)]
pub struct AxisLimits {
    pub min_position: f64,
    pub max_position: f64,
    pub max_velocity: f64,
    pub max_acceleration: f64,
    pub jerk: f64,
}

impl AxisLimits {
    pub fn with_min_position(mut self, position: f64) -> Self {
        self.min_position = position;
        self
    }

    pub fn with_max_position(mut self, position: f64) -> Self {
        self.max_position = position;
        self
    }

    pub fn with_max_velocity(mut self, max_velocity: f64) -> Self {
        self.max_velocity = max_velocity.abs();
        self
    }

    pub fn with_max_acceleration(mut self, max_acceleration: f64) -> Self {
        self.max_acceleration = max_acceleration.abs();
        self
    }

    pub fn with_jerk(mut self, jerk: f64) -> Self {
        self.jerk = jerk.abs();
        self
    }

    /// Check that the limits can be used to plan motion.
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

    pub fn position_in_range(&self, position: f64) -> bool {
        (self.min_position..=self.max_position).contains(&position)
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
