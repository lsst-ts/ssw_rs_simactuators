use serde::{Deserialize, Serialize};

/// The state of an axis at time `tai`, moving with constant jerk.
///
/// A segment is a cubic polynomial in time, so it can be evaluated at any
/// other time with [`PathSegment::at`].
#[derive(Serialize, Deserialize, Default, Clone, Copy, Debug, PartialEq)]
pub struct PathSegment {
    /// Start time of the segment (TAI, seconds).
    pub tai: f64,
    pub position: f64,
    pub velocity: f64,
    pub acceleration: f64,
    pub jerk: f64,
}

impl PathSegment {
    pub fn new(tai: f64, position: f64, velocity: f64, acceleration: f64, jerk: f64) -> Self {
        Self {
            tai,
            position,
            velocity,
            acceleration,
            jerk,
        }
    }

    /// A segment at rest at `position`.
    pub fn stopped(tai: f64, position: f64) -> Self {
        Self::new(tai, position, 0.0, 0.0, 0.0)
    }

    /// Return a copy at the specified tai.
    pub fn at(&self, tai: f64) -> Self {
        let dt = tai - self.tai;

        Self {
            tai,
            position: self.position
                + dt * (self.velocity + dt * (0.5 * self.acceleration + dt * self.jerk / 6.0)),
            velocity: self.velocity + dt * (self.acceleration + dt * (0.5 * self.jerk)),
            acceleration: self.acceleration + dt * self.jerk,
            jerk: self.jerk,
        }
    }

    /// Return a copy with a different jerk (to start a new segment).
    pub fn with_jerk(mut self, jerk: f64) -> Self {
        self.jerk = jerk;
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn at_integrates_constant_jerk() {
        let seg = PathSegment::new(10.0, 1.0, 2.0, 3.0, 6.0);
        let later = seg.at(12.0);
        // dt = 2: p = 1 + 2*2 + 3*4/2 + 6*8/6 = 1 + 4 + 6 + 8
        assert_eq!(later.position, 19.0);
        // v = 2 + 3*2 + 6*4/2
        assert_eq!(later.velocity, 20.0);
        assert_eq!(later.acceleration, 15.0);
        assert_eq!(later.tai, 12.0);
        // Going back gives the original state.
        let back = later.at(10.0);
        assert!((back.position - 1.0).abs() < 1e-12);
        assert!((back.velocity - 2.0).abs() < 1e-12);
    }
}
