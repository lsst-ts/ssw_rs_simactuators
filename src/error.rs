use std::fmt;

/// Errors returned when configuring an actuator or planning motion.
#[derive(Debug, Clone, PartialEq)]
pub enum SimError {
    /// The axis limits cannot be used (non-positive velocity, min >= max, ...).
    InvalidLimits(String),
    /// A position outside `[min_position, max_position]`.
    PositionOutOfRange { position: f64, min: f64, max: f64 },
    /// A target velocity whose magnitude is not smaller than `max_velocity`:
    /// the axis could never catch up with it.
    VelocityOutOfRange { velocity: f64, max: f64 },
    /// Reaching the target would take the axis outside its position limits
    /// (e.g. it is moving too fast towards a limit to stop in time).
    PathOutOfRange { min: f64, max: f64 },
}

impl fmt::Display for SimError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SimError::InvalidLimits(msg) => write!(f, "invalid limits: {msg}"),
            SimError::PositionOutOfRange { position, min, max } => {
                write!(f, "position {position} outside range [{min}, {max}]")
            }
            SimError::VelocityOutOfRange { velocity, max } => {
                write!(f, "|velocity| {velocity} must be smaller than {max}")
            }
            SimError::PathOutOfRange { min, max } => write!(
                f,
                "path to the target would reach positions [{min}, {max}], outside the limits"
            ),
        }
    }
}

impl std::error::Error for SimError {}
