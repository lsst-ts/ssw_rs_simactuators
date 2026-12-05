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

//! Simulate an axis slewing to, then tracking, a slowly moving demand
//! (a new PVT every 50 ms), and print a CSV of the result.
//!
//!     cargo run --example track > track.csv

use rs_simactuators::{AxisLimits, Pvt, SimActuator};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Roughly an elevation axis of a telescope mount (deg, deg/s, ...).
    let limits = AxisLimits::default()
        .with_min_position(15.0)
        .with_max_position(90.0)
        .with_max_velocity(3.5)
        .with_max_acceleration(3.5)
        .with_jerk(14.0);
    let mut axis = SimActuator::new(limits, 0.0, 55.0)?;

    // Demand: a target rising slowly through the sky.
    let demand = |t: f64| (60.0 + 0.004 * t, 0.004);

    let dt = 0.05;
    println!("tai,demand_position,position,velocity,acceleration,kind");
    for i in 0..=(60.0 / dt) as usize {
        let tai = i as f64 * dt;
        let (p, v) = demand(tai);
        axis.set_target(tai, Pvt::new(tai, p, v))?;
        let state = axis.state(tai);
        println!(
            "{tai:.3},{p:.6},{:.6},{:.6},{:.6},{:?}",
            state.position,
            state.velocity,
            state.acceleration,
            axis.kind(tai)
        );
    }
    Ok(())
}
