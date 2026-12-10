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

//! Jerk-limited slew to a target moving at constant velocity.
//!
//! # How it works
//!
//! The target is a PVT demand: position `p_t` and velocity `v_t` at time
//! `t_t`, extrapolated linearly (`p_t + v_t * (t - t_t)`). Working in the
//! frame that moves with the target, the problem becomes: bring the error
//! state (position error, velocity error, acceleration) to `(0, 0, 0)`.
//!
//! In that frame the profile is the classic "S-curve":
//!
//! 1. change the error velocity from its current value to a cruise value
//!    `s * vc` (`s` = direction towards the target);
//! 2. cruise at `s * vc` (only when `vc` reaches the velocity limit);
//! 3. change the error velocity from `s * vc` back to zero.
//!
//! Each velocity change ramps the acceleration up (constant jerk), holds it
//! at `max_acceleration` if needed, and ramps it back down to zero: at most
//! 3 constant-jerk pieces, so a full slew has at most 7 pieces.
//!
//! If the axis is already moving towards the target too fast to stop before
//! reaching it, it stops first (overshooting) and then comes back.
//!
//! The velocity limit applies to the *absolute* velocity `v = u + v_t`
//! (`u` = error velocity), so the cruise limit in the target frame is
//! `max_velocity - s * v_t`: chasing a target that moves away is slower than
//! meeting a target that moves towards you.
//!
//! The cruise velocity is found by bisection when the move is too short to
//! reach the velocity limit. This is not strictly time-optimal in every case
//! (e.g. overshoot-then-return), but it always respects the limits and is
//! robust, which is what a simulator needs.
//!
//! # Position limits
//!
//! A target moving towards a position limit is followed until the axis has
//! to brake to stop exactly at the limit; see [`compute_slew`].

use super::path_segment::PathSegment;
use super::trajectory::{Kind, Path};
use crate::error::SimError;
use crate::limits::AxisLimits;

/// Tolerance to decide if the axis is following the
/// demanded position close enough.
const ON_TARGET_TOLERANCE: f64 = 1e-12;

/// Number of iterations for the short move
/// search.
const N_ITER_SHORT_MOVE_SEARCH: u8 = 200;

/// A position/velocity/time demand.
///
/// The target is at `position` at time `tai` and moves at constant
/// `velocity` from then on (and before then, when extrapolated backwards).
#[derive(serde::Serialize, serde::Deserialize, Default, Clone, Copy, Debug, PartialEq)]
pub struct Pvt {
    /// Time of the demand (TAI, seconds).
    pub tai: f64,
    /// Target position at `tai`.
    pub position: f64,
    /// Target velocity, assumed constant.
    pub velocity: f64,
}

impl Pvt {
    /// Create a demand.
    ///
    /// # Arguments
    ///
    /// * `tai` - Time of the demand (TAI, seconds).
    /// * `position` - Target position at `tai`.
    /// * `velocity` - Target velocity, assumed constant.
    pub fn new(tai: f64, position: f64, velocity: f64) -> Self {
        Self {
            tai,
            position,
            velocity,
        }
    }

    /// Position of the target at `tai`, extrapolated at constant velocity.
    ///
    /// # Arguments
    ///
    /// * `tai` - Time of interest (TAI, seconds); may be before or after
    ///   `self.tai`.
    pub fn position_at(&self, tai: f64) -> f64 {
        self.position + self.velocity * (tai - self.tai)
    }
}

/// Hold `jerk` for `duration` seconds.
#[derive(Clone, Copy, Debug)]
struct Step {
    /// How long to hold `jerk`, in seconds.
    duration: f64,
    /// Jerk to apply during the step.
    jerk: f64,
}

/// Steps shorter than this are dropped from the output path.
const MIN_DURATION: f64 = 1e-9;

/// Jerk-limited profile that takes the velocity from `v0` (with acceleration
/// `a0`) to `v1`, ending with zero acceleration.
///
/// # Arguments
///
/// * `v0` - Initial velocity.
/// * `a0` - Initial acceleration; clamped to `[-max_accel, max_accel]`.
/// * `v1` - Final velocity.
/// * `jerk` - Jerk magnitude to use (positive).
/// * `max_accel` - Maximum acceleration magnitude (positive).
///
/// # Returns
///
/// Three steps: ramp the acceleration towards a peak, hold it (only when the
/// peak reaches `max_accel`), and ramp it back to zero. Unused steps have
/// zero duration.
fn velocity_change(v0: f64, a0: f64, v1: f64, jerk: f64, max_accel: f64) -> [Step; 3] {
    let a0 = a0.clamp(-max_accel, max_accel);
    // Velocity reached if we just ramp the acceleration to zero right away.
    let v_ramp = v0 + a0 * a0.abs() / (2.0 * jerk);
    let dv = v1 - v_ramp;
    if dv == 0.0 {
        return [
            Step {
                duration: a0.abs() / jerk,
                jerk: -a0.signum() * jerk,
            },
            Step {
                duration: 0.0,
                jerk: 0.0,
            },
            Step {
                duration: 0.0,
                jerk: 0.0,
            },
        ];
    }
    let s = dv.signum();
    let need = s * (v1 - v0);
    // Velocity gained ramping a0 -> s*peak -> 0 is s*(2 peak^2 - a0^2) / (2 jerk).
    let mut peak = ((2.0 * jerk * need + a0 * a0) / 2.0).max(0.0).sqrt();
    let mut hold = 0.0;
    if peak > max_accel {
        peak = max_accel;
        hold = (need - (2.0 * peak * peak - a0 * a0) / (2.0 * jerk)) / peak;
    }
    [
        Step {
            duration: ((peak - s * a0) / jerk).max(0.0),
            jerk: s * jerk,
        },
        Step {
            duration: hold.max(0.0),
            jerk: 0.0,
        },
        Step {
            duration: peak / jerk,
            jerk: -s * jerk,
        },
    ]
}

/// Apply `steps` starting from `start`, returning the final state.
///
/// # Arguments
///
/// * `start` - Initial state; its jerk is ignored.
/// * `steps` - Constant-jerk steps to apply, in order.
fn integrate(start: PathSegment, steps: &[Step]) -> PathSegment {
    steps.iter().fold(start, |state, step| {
        state.with_jerk(step.jerk).at(state.tai + step.duration)
    })
}

/// Compute a path that starts at `start` (its jerk is ignored) and ends
/// tracking `target`, respecting `limits`.
///
/// # Arguments
///
/// * `start` - State of the axis when the slew starts; its jerk is ignored
///   and its acceleration is clamped to the acceleration limit.
/// * `target` - The demand to track.
/// * `limits` - Kinematic limits of the axis.
///
/// # Position limits
///
/// Position limits are handled as follows:
///
/// - `target.position` (at `target.tai`) must be within the limits;
/// - if the target moves towards a limit, the path brakes in time to stop
///   exactly at that limit (`Tracking` -> `Stopping` -> `Stopped`);
/// - if the target leaves the range before the axis can catch up with it,
///   the axis slews to the limit and stops there instead;
/// - if any part of the path would still go past a limit (the start state
///   moves too fast towards a limit to stop in time), the target is
///   rejected with [`SimError::PathOutOfRange`].
///
/// # Errors
///
/// * [`SimError::InvalidLimits`] if `limits` are not valid;
/// * [`SimError::VelocityOutOfRange`] if `|target.velocity|` is not smaller
///   than `limits.max_velocity`;
/// * [`SimError::PositionOutOfRange`] if `target.position` is outside the
///   position limits;
/// * [`SimError::PathOutOfRange`] if the path would cross a position limit.
pub fn compute_slew(
    start: PathSegment,
    target: Pvt,
    limits: &AxisLimits,
) -> Result<Path, SimError> {
    limits.validate()?;
    if target.velocity.abs() >= limits.max_velocity {
        return Err(SimError::VelocityOutOfRange {
            velocity: target.velocity,
            max: limits.max_velocity,
        });
    }
    if !limits.position_in_range(target.position) {
        return Err(SimError::PositionOutOfRange {
            position: target.position,
            min: limits.min_position,
            max: limits.max_position,
        });
    }

    let mut path = plan(start, target, limits, Kind::Tracking);

    if target.velocity != 0.0 {
        // The target is heading towards this limit.
        let limit = if target.velocity > 0.0 {
            limits.max_position
        } else {
            limits.min_position
        };
        let brake = velocity_change(
            target.velocity,
            0.0,
            0.0,
            limits.jerk,
            limits.max_acceleration,
        );
        let brake_distance = integrate(
            PathSegment::new(0.0, 0.0, target.velocity, 0.0, 0.0),
            &brake,
        )
        .position;
        // When following the target, start braking here to stop at the limit.
        let t_brake = target.tai + (limit - brake_distance - target.position) / target.velocity;

        if t_brake >= path.end_tai() {
            let state = PathSegment::new(
                t_brake,
                target.position_at(t_brake),
                target.velocity,
                0.0,
                0.0,
            );
            let end = push_steps(&mut path, state, &brake, Kind::Stopping, |s| s);
            path.push(PathSegment::stopped(end.tai, limit), Kind::Stopped);
        } else {
            // Cannot catch up before the target leaves the range.
            let stop = stop_path(start, limits, None);
            path = if (stop.last().position - limit).abs() <= limits.position_tolerance() {
                // Already braking onto the limit (e.g. re-planning while
                // braking): keep braking, ending exactly at the limit.
                stop_path(start, limits, Some(limit))
            } else {
                // Slew to the limit and park there.
                plan(
                    start,
                    Pvt::new(start.tai, limit, 0.0),
                    limits,
                    Kind::Stopped,
                )
            };
        }
    }

    let (min, max) = path.position_extremes();
    let tol = limits.position_tolerance();
    if min < limits.min_position - tol || max > limits.max_position + tol {
        return Err(SimError::PathOutOfRange { min, max });
    }
    Ok(path)
}

/// Apply `steps` from `state`, pushing one segment of `kind` per step
/// (mapped through `transform`); return the state at the end.
///
/// Steps shorter than [`MIN_DURATION`] are applied but not pushed.
///
/// # Arguments
///
/// * `path` - Path to append the segments to.
/// * `state` - Initial state; its jerk is ignored.
/// * `steps` - Constant-jerk steps to apply, in order.
/// * `kind` - Kind given to every pushed segment.
/// * `transform` - Applied to each segment before pushing it (e.g. to
///   convert from the target frame to absolute coordinates); the returned
///   state is *not* transformed.
fn push_steps(
    path: &mut Path,
    mut state: PathSegment,
    steps: &[Step],
    kind: Kind,
    transform: impl Fn(PathSegment) -> PathSegment,
) -> PathSegment {
    for step in steps.iter().filter(|s| s.duration > MIN_DURATION) {
        let seg = state.with_jerk(step.jerk);
        path.push(transform(seg), kind);
        state = seg.at(seg.tai + step.duration);
    }
    state
}

/// Slew from `start` onto `target`, ignoring position limits. The final
/// segment follows the target and has kind `final_kind`.
///
/// # Arguments
///
/// * `start` - State of the axis when the slew starts; its jerk is ignored
///   and its acceleration is clamped to the acceleration limit.
/// * `target` - The demand to slew onto.
/// * `limits` - Kinematic limits; only velocity, acceleration and jerk are
///   used.
/// * `final_kind` - Kind of the last segment (`Tracking`, or `Stopped` when
///   parking at a stationary position).
fn plan(start: PathSegment, target: Pvt, limits: &AxisLimits, final_kind: Kind) -> Path {
    let jerk = limits.jerk;
    let max_accel = limits.max_acceleration;
    let t0 = start.tai;

    // Error state in the frame moving with the target.
    let rel_start = PathSegment::new(
        t0,
        start.position - target.position_at(t0),
        start.velocity - target.velocity,
        start.acceleration.clamp(-max_accel, max_accel),
        0.0,
    );
    // Tolerance for "already on target": relative to the size of the move.
    let tol =
        ON_TARGET_TOLERANCE * (1.0 + limits.max_position.abs().max(limits.min_position.abs()));

    let stop = velocity_change(
        rel_start.velocity,
        rel_start.acceleration,
        0.0,
        jerk,
        max_accel,
    );
    let after_stop = integrate(rel_start, &stop);

    let steps: Vec<Step> = if after_stop.position.abs() <= tol {
        stop.to_vec()
    } else {
        // Direction to move in (in the target frame).
        let s = -after_stop.position.signum();
        // Max error velocity in that direction keeping |u + v_t| <= max_velocity.
        let v_lim = limits.max_velocity - s * target.velocity;

        let profile = |vc: f64| -> (Vec<Step>, f64) {
            let mut steps = velocity_change(
                rel_start.velocity,
                rel_start.acceleration,
                s * vc,
                jerk,
                max_accel,
            )
            .to_vec();
            steps.extend(velocity_change(s * vc, 0.0, 0.0, jerk, max_accel));
            // How far past the target we end (negative = short of it).
            let overshoot = s * integrate(rel_start, &steps).position;
            (steps, overshoot)
        };

        let (mut steps, overshoot) = profile(v_lim);
        if overshoot <= 0.0 {
            // Reach the velocity limit: cruise for the remaining distance.
            steps.insert(
                3,
                Step {
                    duration: -overshoot / v_lim,
                    jerk: 0.0,
                },
            );
            steps
        } else {
            // Short move: find the peak velocity that lands on the target.
            // overshoot(0) < 0 (we stop short), overshoot(v_lim) > 0.
            let (mut lo, mut hi) = (0.0, v_lim);
            for _ in 0..N_ITER_SHORT_MOVE_SEARCH {
                let mid = 0.5 * (lo + hi);
                if profile(mid).1 > 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                }
                if hi - lo <= f64::EPSILON * v_lim {
                    break;
                }
            }
            profile(lo).0
        }
    };

    // Convert back to absolute coordinates: add the target motion.
    let to_absolute = |rel: PathSegment| PathSegment {
        tai: rel.tai,
        position: rel.position + target.position_at(rel.tai),
        velocity: rel.velocity + target.velocity,
        acceleration: rel.acceleration,
        jerk: rel.jerk,
    };

    let mut path = Path::empty();
    let end = push_steps(&mut path, rel_start, &steps, Kind::Slewing, to_absolute);
    // Final segment: exactly on the target, following it.
    path.push(
        PathSegment::new(
            end.tai,
            target.position_at(end.tai),
            target.velocity,
            0.0,
            0.0,
        ),
        final_kind,
    );
    path
}

/// Compute a path that brings `start` to rest as fast as the limits allow.
///
/// Position limits are not checked: the axis stops wherever it can.
///
/// # Arguments
///
/// * `start` - State of the axis when braking starts; its jerk is ignored
///   and its acceleration is clamped to the acceleration limit.
/// * `limits` - Kinematic limits of the axis.
pub fn compute_stop(start: PathSegment, limits: &AxisLimits) -> Path {
    stop_path(start, limits, None)
}

/// Stop as fast as possible. The final (`Stopped`) segment is placed at
/// `final_position` if given (to remove rounding errors), else where the
/// stop ends.
///
/// # Arguments
///
/// * `start` - State of the axis when braking starts; its jerk is ignored
///   and its acceleration is clamped to the acceleration limit.
/// * `limits` - Kinematic limits of the axis.
/// * `final_position` - Where to place the final `Stopped` segment, or
///   `None` to use the position where the stop ends.
fn stop_path(start: PathSegment, limits: &AxisLimits, final_position: Option<f64>) -> Path {
    let mut state = start.with_jerk(0.0);
    state.acceleration = state
        .acceleration
        .clamp(-limits.max_acceleration, limits.max_acceleration);
    let steps = velocity_change(
        state.velocity,
        state.acceleration,
        0.0,
        limits.jerk,
        limits.max_acceleration,
    );
    let mut path = Path::empty();
    let end = push_steps(&mut path, state, &steps, Kind::Stopping, |s| s);
    path.push(
        PathSegment::stopped(end.tai, final_position.unwrap_or(end.position)),
        Kind::Stopped,
    );
    path
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Valid limits shared by the tests.
    fn limits() -> AxisLimits {
        AxisLimits::default()
            .with_min_position(-270.0)
            .with_max_position(270.0)
            .with_max_velocity(10.0)
            .with_max_acceleration(5.0)
            .with_jerk(20.0)
    }

    /// Check continuity of the path and that the limits are respected.
    ///
    /// # Arguments
    ///
    /// * `path` - The path to check.
    /// * `limits` - The limits the path must respect.
    fn check_path(path: &Path, limits: &AxisLimits) {
        let tol = 1e-6;
        let segments = path.segments();
        for pair in segments.windows(2) {
            let end = pair[0].at(pair[1].tai);
            assert!(pair[1].tai >= pair[0].tai, "segments out of order");
            assert!((end.position - pair[1].position).abs() < tol, "{pair:?}");
            assert!((end.velocity - pair[1].velocity).abs() < tol, "{pair:?}");
            assert!(
                (end.acceleration - pair[1].acceleration).abs() < tol,
                "{pair:?}"
            );
        }
        for seg in segments {
            assert!(seg.jerk.abs() <= limits.jerk + tol);
            assert!(seg.acceleration.abs() <= limits.max_acceleration + tol);
        }
        let (t0, t1) = (segments[0].tai, path.last().tai + 1.0);
        let n = 2000;
        for i in 0..=n {
            let state = path.at(t0 + (t1 - t0) * i as f64 / n as f64);
            assert!(
                state.velocity.abs() <= limits.max_velocity + tol,
                "{state:?}"
            );
            assert!(
                state.acceleration.abs() <= limits.max_acceleration + tol,
                "{state:?}"
            );
            assert!(
                state.position >= limits.min_position - tol
                    && state.position <= limits.max_position + tol,
                "{state:?}"
            );
        }
        // Every path ends at rest, or tracking a stationary target.
        assert_eq!(path.last().velocity, 0.0);
    }

    /// The path is tracking `target` from `end_tai()` on.
    ///
    /// # Arguments
    ///
    /// * `path` - The path to check.
    /// * `target` - The target the path must be tracking.
    fn check_on_target(path: &Path, target: Pvt) {
        let t = path.end_tai();
        assert_eq!(path.kind_at(t), Kind::Tracking);
        let end = path.at(t);
        assert!(
            (end.position - target.position_at(t)).abs() < 1e-9,
            "{end:?}"
        );
        assert!((end.velocity - target.velocity).abs() < 1e-9);
        assert_eq!(end.acceleration, 0.0);
    }

    /// The path ends stopped exactly at `limit`.
    ///
    /// # Arguments
    ///
    /// * `path` - The path to check.
    /// * `limit` - The position where the path must stop.
    fn check_stops_at(path: &Path, limit: f64) {
        assert_eq!(path.kind_at(path.last().tai), Kind::Stopped);
        assert_eq!(path.last().position, limit);
    }

    #[test]
    fn velocity_change_reaches_target_velocity() {
        for (v0, a0, v1) in [
            (0.0, 0.0, 10.0),
            (0.0, 0.0, 0.1),
            (3.0, -4.0, 8.0),
            (5.0, 5.0, -5.0),
        ] {
            let steps = velocity_change(v0, a0, v1, 20.0, 5.0);
            let end = integrate(PathSegment::new(0.0, 0.0, v0, a0, 0.0), &steps);
            assert!((end.velocity - v1).abs() < 1e-9, "{v0} {a0} {v1}: {end:?}");
            assert!(end.acceleration.abs() < 1e-9);
        }
    }

    #[test]
    fn long_slew_from_rest() {
        let limits = limits();
        let target = Pvt::new(0.0, 100.0, 0.0);
        let path = compute_slew(PathSegment::stopped(0.0, 0.0), target, &limits).unwrap();
        check_path(&path, &limits);
        check_on_target(&path, target);
        // Should reach max velocity and acceleration: 7 pieces + final.
        assert_eq!(path.segments().len(), 8);
    }

    #[test]
    fn short_slew_from_rest() {
        let limits = limits();
        let target = Pvt::new(0.0, -0.01, 0.0);
        let path = compute_slew(PathSegment::stopped(0.0, 0.0), target, &limits).unwrap();
        check_path(&path, &limits);
        check_on_target(&path, target);
    }

    #[test]
    fn slew_to_moving_target() {
        let limits = limits();
        for velocity in [-9.0, -1.0, 0.5, 9.0] {
            let target = Pvt::new(5.0, 20.0, velocity);
            let path = compute_slew(PathSegment::stopped(0.0, -30.0), target, &limits).unwrap();
            check_path(&path, &limits);
            check_on_target(&path, target);
        }
    }

    #[test]
    fn slew_while_moving_away() {
        // Moving fast in the wrong direction: must stop, then come back.
        let limits = limits();
        let start = PathSegment::new(0.0, 0.0, 9.0, 3.0, 0.0);
        let target = Pvt::new(0.0, -10.0, 0.0);
        let path = compute_slew(start, target, &limits).unwrap();
        check_path(&path, &limits);
        check_on_target(&path, target);
    }

    #[test]
    fn slew_with_overshoot() {
        // Moving fast towards a close target: cannot stop in time.
        let limits = limits();
        let start = PathSegment::new(0.0, 0.0, 10.0, 0.0, 0.0);
        let target = Pvt::new(0.0, 1.0, 0.0);
        let path = compute_slew(start, target, &limits).unwrap();
        check_path(&path, &limits);
        check_on_target(&path, target);
        let max_pos = (0..1000)
            .map(|i| path.at(i as f64 * 0.01).position)
            .fold(f64::MIN, f64::max);
        assert!(max_pos > 1.0, "expected an overshoot");
    }

    #[test]
    fn already_on_target() {
        let limits = limits();
        let target = Pvt::new(0.0, 1.0, 0.5);
        let start = PathSegment::new(2.0, 2.0, 0.5, 0.0, 0.0);
        let path = compute_slew(start, target, &limits).unwrap();
        // Tracking right away (the stop at the max limit comes later).
        assert_eq!(path.end_tai(), 2.0);
        assert_eq!(path.kind_at(2.0), Kind::Tracking);
        check_on_target(&path, target);
    }

    #[test]
    fn rejects_bad_targets() {
        let limits = limits();
        let start = PathSegment::stopped(0.0, 0.0);
        assert!(matches!(
            compute_slew(start, Pvt::new(0.0, 0.0, 10.0), &limits),
            Err(SimError::VelocityOutOfRange { .. })
        ));
        assert!(matches!(
            compute_slew(start, Pvt::new(0.0, 300.0, 0.0), &limits),
            Err(SimError::PositionOutOfRange { .. })
        ));
    }

    #[test]
    fn random_slews() {
        // Random start states (within limits) and moving targets, many of
        // them close to the position limits.
        use rand::{RngExt, SeedableRng};
        let mut rng = rand::rngs::Xoshiro256PlusPlus::seed_from_u64(1234);
        let mut normal = || rng.sample::<f64, _>(rand_distr::StandardNormal);
        let limits = limits();
        let (mut tracking, mut parked, mut rejected) = (0, 0, 0);
        for _ in 0..5000 {
            let start = PathSegment::new(
                0.0,
                (normal() * 150.0).clamp(-269.0, 269.0),
                (normal() * 4.0).clamp(-9.9, 9.9),
                (normal() * 2.0).clamp(-5.0, 5.0),
                0.0,
            );
            // Skip start states that cannot avoid exceeding max_velocity
            // (they never come out of a previous path).
            let v_ramp = start.velocity
                + start.acceleration * start.acceleration.abs() / (2.0 * limits.jerk);
            if v_ramp.abs() > limits.max_velocity {
                continue;
            }
            let target = Pvt::new(
                normal(),
                (normal() * 150.0).clamp(-269.0, 269.0),
                (normal() * 3.0).clamp(-9.9, 9.9),
            );
            match compute_slew(start, target, &limits) {
                Ok(path) => {
                    check_path(&path, &limits);
                    if path.kind_at(path.end_tai()) == Kind::Tracking {
                        check_on_target(&path, target);
                        tracking += 1;
                    } else {
                        let limit = if target.velocity > 0.0 {
                            limits.max_position
                        } else {
                            limits.min_position
                        };
                        check_stops_at(&path, limit);
                        parked += 1;
                    }
                }
                Err(SimError::PathOutOfRange { .. }) => {
                    // Only allowed when even the fastest stop crosses a limit.
                    let (min, max) = compute_stop(start, &limits).position_extremes();
                    assert!(
                        min < limits.min_position || max > limits.max_position,
                        "{start:?} {target:?}"
                    );
                    rejected += 1;
                }
                Err(e) => panic!("{e}"),
            }
        }
        // Make sure every branch was exercised.
        assert!(
            tracking > 1000 && parked > 10 && rejected > 10,
            "{tracking} {parked} {rejected}"
        );
    }

    #[test]
    fn tracking_stops_at_limit() {
        let limits = limits();
        let target = Pvt::new(0.0, 200.0, 2.0);
        let path = compute_slew(PathSegment::stopped(0.0, 190.0), target, &limits).unwrap();
        check_path(&path, &limits);
        check_on_target(&path, target);
        check_stops_at(&path, 270.0);
        // Tracks until it must brake, well after the slew.
        let brake_start = path
            .kinds()
            .iter()
            .position(|k| *k == Kind::Stopping)
            .map(|i| path.segments()[i].tai)
            .unwrap();
        assert!(brake_start > 30.0 && brake_start < 35.0, "{brake_start}");

        // Same for the min limit.
        let target = Pvt::new(0.0, -200.0, -2.0);
        let path = compute_slew(PathSegment::stopped(0.0, -190.0), target, &limits).unwrap();
        check_path(&path, &limits);
        check_stops_at(&path, -270.0);
    }

    #[test]
    fn replan_while_braking_at_limit() {
        // Re-planning on the same target line while braking for the limit
        // must keep braking (Stopping), not turn into a slew.
        let limits = limits();
        let target = Pvt::new(0.0, 200.0, 2.0);
        let first = compute_slew(PathSegment::stopped(0.0, 200.0), target, &limits).unwrap();
        let brake_start = first.segments()[first
            .kinds()
            .iter()
            .position(|k| *k == Kind::Stopping)
            .unwrap()]
        .tai;
        let mut path = first.clone();
        let mut tai = brake_start;
        while tai < first.last().tai {
            tai += 0.05;
            if !limits.position_in_range(target.position_at(tai)) {
                break;
            }
            path = compute_slew(
                path.at(tai),
                Pvt::new(tai, target.position_at(tai), 2.0),
                &limits,
            )
            .unwrap();
            assert_eq!(path.kind_at(tai), Kind::Stopping, "at {tai}");
            check_path(&path, &limits);
            check_stops_at(&path, 270.0);
            // Same motion as originally planned.
            let t = tai + 0.02;
            assert!((path.at(t).position - first.at(t).position).abs() < 1e-9);
        }
    }

    #[test]
    fn target_leaving_range_before_arrival() {
        // Target starts in range but will be past the max limit before the
        // axis can catch it: park at the limit instead.
        let limits = limits();
        let target = Pvt::new(0.0, 268.0, 5.0);
        let path = compute_slew(PathSegment::stopped(0.0, 0.0), target, &limits).unwrap();
        check_path(&path, &limits);
        assert_eq!(path.kind_at(path.end_tai()), Kind::Stopped);
        check_stops_at(&path, 270.0);
    }

    #[test]
    fn rejects_path_through_limit() {
        // Moving fast towards the max limit: cannot stop before it.
        let limits = limits();
        let start = PathSegment::new(0.0, 265.0, 9.9, 0.0, 0.0);
        assert!(matches!(
            compute_slew(start, Pvt::new(0.0, 0.0, 0.0), &limits),
            Err(SimError::PathOutOfRange { .. })
        ));
    }

    #[test]
    fn stop_from_motion() {
        let limits = limits();
        let start = PathSegment::new(0.0, 0.0, 8.0, -2.0, 0.0);
        let path = compute_stop(start, &limits);
        check_path(&path, &limits);
        let end = path.at(path.last().tai + 1.0);
        assert_eq!(end.velocity, 0.0);
        assert_eq!(path.kind_at(path.end_tai()), Kind::Stopped);
    }
}
