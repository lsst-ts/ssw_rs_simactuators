//! Trajectories made of constant-jerk segments, and how to plan them.

pub mod path_segment;
pub mod slew;
pub mod trajectory;

pub use path_segment::PathSegment;
pub use slew::{Pvt, compute_slew, compute_stop};
pub use trajectory::{Kind, Path};
