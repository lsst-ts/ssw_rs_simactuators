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

//! A single constant-jerk piece of a trajectory.

use serde::{Deserialize, Serialize};

/// The state of an axis at time `tai`, moving with constant jerk.
///
/// A segment is a cubic polynomial in time, so it can be evaluated at any
/// other time with [`PathSegment::at`].
#[derive(Serialize, Deserialize, Default, Clone, Copy, Debug, PartialEq)]
pub struct PathSegment {
    /// Start time of the segment (TAI, seconds).
    pub tai: f64,
    /// Position at `tai`.
    pub position: f64,
    /// Velocity at `tai`.
    pub velocity: f64,
    /// Acceleration at `tai`.
    pub acceleration: f64,
    /// Jerk, constant for the whole segment.
    pub jerk: f64,
}

impl PathSegment {
    /// Create a segment from the state of the axis at `tai`.
    ///
    /// # Arguments
    ///
    /// * `tai` - Start time of the segment (TAI, seconds).
    /// * `position` - Position at `tai`.
    /// * `velocity` - Velocity at `tai`.
    /// * `acceleration` - Acceleration at `tai`.
    /// * `jerk` - Jerk, constant for the whole segment.
    pub fn new(tai: f64, position: f64, velocity: f64, acceleration: f64, jerk: f64) -> Self {
        Self {
            tai,
            position,
            velocity,
            acceleration,
            jerk,
        }
    }

    /// A segment at rest at `position`: zero velocity, acceleration and jerk.
    ///
    /// # Arguments
    ///
    /// * `tai` - Start time of the segment (TAI, seconds).
    /// * `position` - Position where the axis rests.
    pub fn stopped(tai: f64, position: f64) -> Self {
        Self::new(tai, position, 0.0, 0.0, 0.0)
    }

    /// Return the state at another time, keeping the same jerk.
    ///
    /// The segment is evaluated as a cubic polynomial, so `tai` may be
    /// before or after `self.tai`.
    ///
    /// # Arguments
    ///
    /// * `tai` - Time at which to evaluate the segment (TAI, seconds).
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

    /// Minimum and maximum position between `self.tai` and
    /// `self.tai + duration`.
    ///
    /// Takes into account turning points inside the interval, not only its
    /// end points.
    ///
    /// # Arguments
    ///
    /// * `duration` - Length of the interval, in seconds; must be `>= 0`.
    ///
    /// # Returns
    ///
    /// `(min, max)` positions over the interval.
    pub fn position_extremes(&self, duration: f64) -> (f64, f64) {
        let mut min = self.position.min(self.at(self.tai + duration).position);
        let mut max = self.position.max(self.at(self.tai + duration).position);
        // Interior extremes are where v + a*dt + j*dt^2/2 = 0.
        let (v, a, j) = (self.velocity, self.acceleration, self.jerk);
        let mut roots = [f64::NAN; 2];
        if j == 0.0 {
            if a != 0.0 {
                roots[0] = -v / a;
            }
        } else {
            let disc = a * a - 2.0 * j * v;
            if disc >= 0.0 {
                roots = [(-a + disc.sqrt()) / j, (-a - disc.sqrt()) / j];
            }
        }
        for dt in roots.into_iter().filter(|dt| *dt > 0.0 && *dt < duration) {
            let p = self.at(self.tai + dt).position;
            min = min.min(p);
            max = max.max(p);
        }
        (min, max)
    }

    /// Return a copy with a different jerk (to start a new segment).
    ///
    /// # Arguments
    ///
    /// * `jerk` - The jerk of the new segment.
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
