# rs_simactuators

Generic single-axis actuator simulator in Rust, for simulating telescope
mount axes, domes and mirror support actuators.

This is meant to be a Rust version of the Python package
[ts_simactuators](https://github.com/lsst-ts/ts_simactuators).

An axis has position limits, a maximum velocity, a maximum acceleration and
a constant jerk. It follows position/velocity/time (PVT) demands with
jerk-limited motion, stops at its position limits, and can add Gaussian
noise to its measurements.

## Usage

```rust
use rs_simactuators::{AxisLimits, Pvt, SimActuator};

let limits = AxisLimits::default()
    .with_min_position(15.0)
    .with_max_position(90.0)
    .with_max_velocity(3.5)
    .with_max_acceleration(3.5)
    .with_jerk(14.0);
let mut axis = SimActuator::new(limits, 0.0, 20.0)?.with_noise(1e-4, 0.0, 42);

// Track a target at 60 moving at 0.004/s.
axis.set_target(0.0, Pvt::new(0.0, 60.0, 0.004))?;

let state = axis.state(30.0); // true position, velocity, acceleration
let measured = axis.measure(30.0); // with noise
let kind = axis.kind(30.0); // Slewing, Tracking, Stopping or Stopped
```

## Example

`examples/track.rs` simulates an axis tracking a moving demand and prints
a CSV:

```sh
cargo run --example track -- --help
cargo run --example track -- --demand-velocity 0.5 --duration 70 > track.csv
```

## Development

```sh
cargo test
cargo clippy --all-targets -- -D warnings
cargo fmt --check
cargo deny check
```

## License

GPL-3.0-or-later; see [LICENSE](LICENSE) and [COPYRIGHT](COPYRIGHT).
