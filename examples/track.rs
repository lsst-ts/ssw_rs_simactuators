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

//! Simulate an axis slewing to, then tracking, a demand moving at constant
//! velocity (a new PVT every `--dt` seconds), and print a CSV of the result.
//!
//!     cargo run --example track > track.csv
//!     cargo run --example track -- --help
//!     cargo run --example track -- --demand-velocity 0.5 --duration 120
//!     cargo run --example track -- --limits limits.json --jerk 20
//!
//! Defaults are roughly an elevation axis of a telescope mount (deg, deg/s,
//! ...). Limits are taken, in increasing priority, from those defaults, from
//! `--limits` (a JSON file with the `AxisLimits` fields), and from the
//! individual limit options.

use std::path::PathBuf;

use clap::Parser;
use rs_simactuators::{AxisLimits, Pvt, SimActuator};

#[derive(Parser, Debug)]
#[command(about = "Simulate an axis tracking a moving demand; print CSV to stdout")]
#[command(allow_negative_numbers = true)]
struct Args {
    /// JSON file with the axis limits (min_position, max_position,
    /// max_velocity, max_acceleration, jerk).
    #[arg(long, value_name = "FILE")]
    limits: Option<PathBuf>,
    /// Minimum position [default: 15].
    #[arg(long)]
    min_position: Option<f64>,
    /// Maximum position [default: 90].
    #[arg(long)]
    max_position: Option<f64>,
    /// Maximum velocity [default: 3.5].
    #[arg(long)]
    max_velocity: Option<f64>,
    /// Maximum acceleration [default: 3.5].
    #[arg(long)]
    max_acceleration: Option<f64>,
    /// Jerk [default: 14].
    #[arg(long)]
    jerk: Option<f64>,

    /// Initial position of the axis (at rest).
    #[arg(long, default_value_t = 55.0)]
    start_position: f64,
    /// Demand position at t = 0.
    #[arg(long, default_value_t = 60.0)]
    demand_position: f64,
    /// Demand velocity (constant).
    #[arg(long, default_value_t = 0.004)]
    demand_velocity: f64,

    /// Simulated time, in seconds.
    #[arg(long, default_value_t = 60.0)]
    duration: f64,
    /// Interval between demands (and CSV rows), in seconds.
    #[arg(long, default_value_t = 0.05)]
    dt: f64,

    /// Position measurement noise (1 sigma).
    #[arg(long, default_value_t = 1e-4)]
    position_noise: f64,
    /// Velocity measurement noise (1 sigma).
    #[arg(long, default_value_t = 1e-4)]
    velocity_noise: f64,
    /// Seed for the noise.
    #[arg(long, default_value_t = 42)]
    seed: u64,
}

impl Args {
    fn axis_limits(&self) -> Result<AxisLimits, Box<dyn std::error::Error>> {
        let mut limits = match &self.limits {
            Some(path) => serde_json::from_str(&std::fs::read_to_string(path)?)?,
            None => AxisLimits::default()
                .with_min_position(15.0)
                .with_max_position(90.0)
                .with_max_velocity(3.5)
                .with_max_acceleration(3.5)
                .with_jerk(14.0),
        };
        if let Some(v) = self.min_position {
            limits = limits.with_min_position(v);
        }
        if let Some(v) = self.max_position {
            limits = limits.with_max_position(v);
        }
        if let Some(v) = self.max_velocity {
            limits = limits.with_max_velocity(v);
        }
        if let Some(v) = self.max_acceleration {
            limits = limits.with_max_acceleration(v);
        }
        if let Some(v) = self.jerk {
            limits = limits.with_jerk(v);
        }
        Ok(limits)
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = Args::parse();
    if !(args.dt > 0.0 && args.duration >= 0.0) {
        return Err("--dt must be positive and --duration non-negative".into());
    }
    let limits = args.axis_limits()?;
    let mut axis = SimActuator::new(limits, 0.0, args.start_position)?.with_noise(
        args.position_noise,
        args.velocity_noise,
        args.seed,
    );

    let demand = |t: f64| args.demand_position + args.demand_velocity * t;

    // Rejected demands (e.g. past a position limit) are reported in the
    // `accepted` column, and on stderr when the kind of error changes; the axis
    // keeps its previous motion.
    let mut last_error = None;

    println!(
        "tai,demand_position,accepted,position,measured_position,velocity,acceleration,kind,at_limit"
    );
    for i in 0..=(args.duration / args.dt).round() as usize {
        let tai = i as f64 * args.dt;
        let p = demand(tai);
        let accepted = match axis.set_target(tai, Pvt::new(tai, p, args.demand_velocity)) {
            Ok(()) => {
                last_error = None;
                true
            }
            Err(e) => {
                let kind = std::mem::discriminant(&e);
                if last_error != Some(kind) {
                    eprintln!("t={tai:.3}: demand rejected: {e}");
                    last_error = Some(kind);
                }
                false
            }
        };
        let state = axis.state(tai);
        let measured = axis.measure(tai);
        let at_limit = axis
            .at_limit(tai)
            .map_or(String::new(), |l| format!("{l:?}"));
        println!(
            "{tai:.3},{p:.6},{accepted},{:.6},{:.6},{:.6},{:.6},{:?},{at_limit}",
            state.position,
            measured.position,
            state.velocity,
            state.acceleration,
            axis.kind(tai),
        );
    }
    Ok(())
}
