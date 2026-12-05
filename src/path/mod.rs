//! Trajectories made of constant-jerk segments, and how to plan them.

pub mod path_segment;
pub mod trajectory;

pub use path_segment::PathSegment;
pub use trajectory::{Kind, Path};
