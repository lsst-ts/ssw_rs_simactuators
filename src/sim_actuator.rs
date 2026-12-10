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

//! The simulated actuator: follows PVT demands within its limits.

use crate::error::SimError;
use crate::limits::{AxisLimits, Limit};
use crate::path::{Kind, Path, PathSegment, Pvt, compute_slew, compute_stop};

/// Simulated axis that follows PVT demands within its kinematic limits.
///
/// The actuator always holds a [`Path`]; every command (`set_target`,
/// `stop`) replaces it with a new path that starts from the actuator's state
/// at the time of the command, so motion is continuous in position,
/// velocity and acceleration.
///
/// Typical tracking loop:
///
/// ```
/// use rs_simactuators::{AxisLimits, Pvt, SimActuator};
///
/// let limits = AxisLimits::default()
///     .with_min_position(-90.0)
///     .with_max_position(90.0)
///     .with_max_velocity(3.5)
///     .with_max_acceleration(3.5)
///     .with_jerk(14.0);
/// let mut axis = SimActuator::new(limits, 0.0, 0.0).unwrap();
///
/// // A new demand every 50 ms.
/// for i in 0..100 {
///     let tai = i as f64 * 0.05;
///     axis.set_target(tai, Pvt::new(tai, 10.0 + 0.01 * tai, 0.01)).unwrap();
/// }
/// let state = axis.state(5.0);
/// assert!((state.position - 10.05).abs() < 1e-6);
/// ```
#[derive(Clone, Debug)]
pub struct SimActuator {
    /// Kinematic limits of the axis.
    limits: AxisLimits,
    /// The path currently being followed.
    path: Path,
    /// The target being tracked, if any (`None` after a stop).
    target: Option<Pvt>,
}

impl SimActuator {
    /// Create an actuator at rest at `position` at time `tai`.
    ///
    /// # Arguments
    ///
    /// * `limits` - Kinematic limits of the axis.
    /// * `tai` - Initial time (TAI, seconds).
    /// * `position` - Initial position; must be within the position limits.
    ///
    /// # Errors
    ///
    /// [`SimError::InvalidLimits`] if `limits` are not valid (see
    /// [`AxisLimits::validate`]), or [`SimError::PositionOutOfRange`] if
    /// `position` is outside the position limits.
    pub fn new(limits: AxisLimits, tai: f64, position: f64) -> Result<Self, SimError> {
        limits.validate()?;
        if !limits.position_in_range(position) {
            return Err(SimError::PositionOutOfRange {
                position,
                min: limits.min_position,
                max: limits.max_position,
            });
        }
        Ok(Self {
            limits,
            path: Path::stopped(tai, position),
            target: None,
        })
    }

    /// The kinematic limits of the axis.
    pub fn limits(&self) -> &AxisLimits {
        &self.limits
    }

    /// The path the actuator is following.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// The last target accepted by [`Self::set_target`], if still tracking it.
    pub fn target(&self) -> Option<Pvt> {
        self.target
    }

    /// Command the actuator, at time `tai`, to track `target`.
    ///
    /// If the target moves towards a position limit, the actuator follows it
    /// and then brakes to stop exactly at the limit. If it cannot catch up
    /// before the target leaves the range, it goes to the limit and stops.
    ///
    /// # Arguments
    ///
    /// * `tai` - Time of the command (TAI, seconds); the new path starts from
    ///   the actuator's state at this time.
    /// * `target` - The demand to track.
    ///
    /// # Errors
    ///
    /// On error the current motion is left unchanged. Errors are:
    ///
    /// * [`SimError::PositionOutOfRange`] if the target position at
    ///   `target.tai` is outside the position limits;
    /// * [`SimError::VelocityOutOfRange`] if the target velocity magnitude is
    ///   not smaller than the maximum velocity;
    /// * [`SimError::PathOutOfRange`] if the path would cross a limit (the
    ///   actuator is moving too fast towards it to stop in time).
    pub fn set_target(&mut self, tai: f64, target: Pvt) -> Result<(), SimError> {
        let start = self.path.at(tai);
        self.path = compute_slew(start, target, &self.limits)?;
        self.target = Some(target);
        Ok(())
    }

    /// Command the actuator, at time `tai`, to stop as fast as it can.
    ///
    /// Clears the current target.
    ///
    /// # Arguments
    ///
    /// * `tai` - Time of the command (TAI, seconds); braking starts from the
    ///   actuator's state at this time.
    pub fn stop(&mut self, tai: f64) {
        let start = self.path.at(tai);
        self.path = compute_stop(start, &self.limits);
        self.target = None;
    }

    /// True state (no noise) at `tai`.
    ///
    /// # Arguments
    ///
    /// * `tai` - Time of interest (TAI, seconds).
    pub fn state(&self, tai: f64) -> PathSegment {
        self.path.at(tai)
    }

    /// What the actuator is doing at `tai`.
    ///
    /// # Arguments
    ///
    /// * `tai` - Time of interest (TAI, seconds).
    pub fn kind(&self, tai: f64) -> Kind {
        self.path.kind_at(tai)
    }

    /// Time at which the current slew/stop ends: on target, or at rest.
    pub fn end_tai(&self) -> f64 {
        self.path.end_tai()
    }

    /// Which position limit the actuator is at at `tai`, if any, like a
    /// limit switch.
    ///
    /// This is based on position only, so it is also reported when a target
    /// is deliberately placed at the limit, not just when the actuator
    /// stopped there because the target ran out of range.
    ///
    /// # Arguments
    ///
    /// * `tai` - Time of interest (TAI, seconds).
    pub fn at_limit(&self, tai: f64) -> Option<Limit> {
        self.limits.limit_at(self.state(tai).position)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::SimError;

    /// Valid limits shared by the tests.
    fn limits() -> AxisLimits {
        AxisLimits::default()
            .with_min_position(-270.0)
            .with_max_position(270.0)
            .with_max_velocity(4.0)
            .with_max_acceleration(2.0)
            .with_jerk(8.0)
    }

    #[test]
    fn rejects_invalid_setup() {
        assert!(SimActuator::new(AxisLimits::default(), 0.0, 0.0).is_err());
        assert!(SimActuator::new(limits(), 0.0, 300.0).is_err());
    }

    #[test]
    fn slew_then_track() {
        let mut axis = SimActuator::new(limits(), 0.0, 0.0).unwrap();
        assert_eq!(axis.kind(0.0), Kind::Stopped);

        let target = Pvt::new(1.0, 45.0, 0.1);
        axis.set_target(1.0, target).unwrap();
        assert_eq!(axis.kind(1.5), Kind::Slewing);
        let done = axis.end_tai();
        assert_eq!(axis.kind(done), Kind::Tracking);
        let state = axis.state(done + 10.0);
        assert!((state.position - target.position_at(done + 10.0)).abs() < 1e-9);
        assert!((state.velocity - 0.1).abs() < 1e-12);
    }

    #[test]
    fn retarget_mid_slew_is_continuous() {
        let mut axis = SimActuator::new(limits(), 0.0, 0.0).unwrap();
        axis.set_target(0.0, Pvt::new(0.0, 50.0, 0.0)).unwrap();
        let before = axis.state(3.0);
        axis.set_target(3.0, Pvt::new(3.0, -20.0, -0.5)).unwrap();
        let after = axis.state(3.0);
        assert!((before.position - after.position).abs() < 1e-12);
        assert!((before.velocity - after.velocity).abs() < 1e-12);
        assert!((before.acceleration - after.acceleration).abs() < 1e-12);
    }

    #[test]
    fn bad_target_keeps_current_motion() {
        let mut axis = SimActuator::new(limits(), 0.0, 0.0).unwrap();
        axis.set_target(0.0, Pvt::new(0.0, 10.0, 0.0)).unwrap();
        let path = axis.path().clone();
        assert!(axis.set_target(1.0, Pvt::new(1.0, 1000.0, 0.0)).is_err());
        assert_eq!(axis.path(), &path);
    }

    #[test]
    fn at_limit() {
        let mut axis = SimActuator::new(limits(), 0.0, 0.0).unwrap();
        assert_eq!(axis.at_limit(0.0), None);
        // Commanded to the min limit: reported once there.
        axis.set_target(0.0, Pvt::new(0.0, -270.0, 0.0)).unwrap();
        assert_eq!(axis.at_limit(1.0), None);
        assert_eq!(axis.at_limit(axis.end_tai()), Some(Limit::Min));
        // Moving away clears it.
        axis.set_target(500.0, Pvt::new(500.0, 0.0, 0.0)).unwrap();
        assert_eq!(axis.at_limit(axis.end_tai()), None);
    }

    #[test]
    fn stop() {
        let mut axis = SimActuator::new(limits(), 0.0, 0.0).unwrap();
        axis.set_target(0.0, Pvt::new(0.0, 100.0, 0.0)).unwrap();
        axis.stop(5.0);
        assert_eq!(axis.kind(5.1), Kind::Stopping);
        assert_eq!(axis.target(), None);
        let end = axis.end_tai();
        assert_eq!(axis.kind(end), Kind::Stopped);
        assert_eq!(axis.state(end + 1.0).velocity, 0.0);
    }

    #[test]
    fn tracks_a_stream_of_demands() {
        // Sinusoidal demand, sampled every 50 ms like a telescope tracking loop.
        let mut axis = SimActuator::new(limits(), 0.0, 0.0).unwrap();
        let demand = |t: f64| (10.0 + 2.0 * (0.05 * t).sin(), 0.1 * (0.05 * t).cos());
        let dt = 0.05;
        let mut max_error_after_settle: f64 = 0.0;
        for i in 0..4000 {
            let tai = i as f64 * dt;
            let (p, v) = demand(tai);
            axis.set_target(tai, Pvt::new(tai, p, v)).unwrap();
            if tai > 30.0 {
                let err = axis.state(tai + dt / 2.0).position - demand(tai + dt / 2.0).0;
                max_error_after_settle = max_error_after_settle.max(err.abs());
            }
        }
        // Error is dominated by the linear extrapolation between demands.
        assert!(max_error_after_settle < 1e-4, "{max_error_after_settle}");
    }

    #[test]
    fn demand_stream_running_into_limit() {
        // Like an elevation axis following a target that rises past 90 deg.
        let limits = AxisLimits::default()
            .with_min_position(15.0)
            .with_max_position(90.0)
            .with_max_velocity(3.5)
            .with_max_acceleration(3.5)
            .with_jerk(14.0);
        let mut axis = SimActuator::new(limits, 0.0, 80.0).unwrap();
        let velocity = 0.5;
        let demand = |t: f64| 80.0 + velocity * t; // reaches 90 at t = 20
        let dt = 0.05;
        let mut rejected_from = None;
        for i in 0..1200 {
            let tai = i as f64 * dt;
            match axis.set_target(tai, Pvt::new(tai, demand(tai), velocity)) {
                Ok(()) => assert!(rejected_from.is_none(), "accepted again at {tai}"),
                Err(SimError::PositionOutOfRange { .. }) => {
                    rejected_from.get_or_insert(tai);
                }
                Err(e) => panic!("{e} at {tai}"),
            }
            let state = axis.state(tai);
            assert!(state.position <= 90.0 + 1e-9, "{state:?}");
            if state.position < 89.999 {
                assert_eq!(axis.at_limit(tai), None, "{state:?}");
            }
            if (1.0..19.0).contains(&tai) {
                assert!(
                    (state.position - demand(tai)).abs() < 1e-9,
                    "{tai} {state:?}"
                );
                assert_eq!(axis.kind(tai), Kind::Tracking);
            }
            if tai >= 1.0 {
                // Track, brake, then stop: never slewing again.
                assert_ne!(axis.kind(tai), Kind::Slewing, "{tai}");
            }
        }
        assert!((rejected_from.unwrap() - 20.0).abs() <= dt + 1e-9);
        let end = axis.state(60.0);
        assert_eq!(axis.at_limit(60.0), Some(Limit::Max));
        assert_eq!(end.position, 90.0);
        assert_eq!(end.velocity, 0.0);
        assert_eq!(axis.kind(60.0), Kind::Stopped);
    }
}
