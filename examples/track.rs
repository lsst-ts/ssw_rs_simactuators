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
    let mut axis = SimActuator::new(limits, 0.0, 55.0)?.with_noise(1e-4, 1e-4, 42);

    // Demand: a target rising slowly through the sky.
    let demand = |t: f64| (60.0 + 0.004 * t, 0.004);

    let dt = 0.05;
    println!("tai,demand_position,position,measured_position,velocity,acceleration,kind");
    for i in 0..=(60.0 / dt) as usize {
        let tai = i as f64 * dt;
        let (p, v) = demand(tai);
        axis.set_target(tai, Pvt::new(tai, p, v))?;
        let state = axis.state(tai);
        let measured = axis.measure(tai);
        println!(
            "{tai:.3},{p:.6},{:.6},{:.6},{:.6},{:.6},{:?}",
            state.position,
            measured.position,
            state.velocity,
            state.acceleration,
            axis.kind(tai)
        );
    }
    Ok(())
}
