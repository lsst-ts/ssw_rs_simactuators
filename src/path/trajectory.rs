use serde::{Deserialize, Serialize};

use super::path_segment::PathSegment;

/// What the axis is doing.
#[derive(Serialize, Deserialize, Default, Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    #[default]
    Stopped,
    /// Moving to catch up with a target.
    Slewing,
    /// Following a target (constant velocity, possibly zero).
    Tracking,
    /// Decelerating to a stop.
    Stopping,
}

/// A trajectory made of consecutive constant-jerk segments.
///
/// Segment `i` is valid from `segments[i].tai` to `segments[i + 1].tai`; the
/// last segment extends forever. `kind` describes the motion before the last
/// segment starts; see [`Path::kind_at`].
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct Path {
    pub segments: Vec<PathSegment>,
    pub kind: Kind,
}

impl Path {
    /// A path at rest at `position`.
    pub fn stopped(tai: f64, position: f64) -> Self {
        Self {
            segments: vec![PathSegment::stopped(tai, position)],
            kind: Kind::Stopped,
        }
    }

    /// Time at which the last (final) segment starts: the end of a slew.
    pub fn end_tai(&self) -> f64 {
        self.last().tai
    }

    fn last(&self) -> &PathSegment {
        self.segments.last().expect("a path has at least one segment")
    }

    /// State of the axis at `tai`. Times before the first segment are
    /// extrapolated from it.
    pub fn at(&self, tai: f64) -> PathSegment {
        // Index of the last segment starting at or before tai.
        let idx = self.segments.partition_point(|s| s.tai <= tai);
        self.segments[idx.saturating_sub(1)].at(tai)
    }

    /// What the axis is doing at `tai`.
    pub fn kind_at(&self, tai: f64) -> Kind {
        if tai < self.end_tai() {
            return self.kind;
        }
        match self.kind {
            Kind::Slewing => Kind::Tracking,
            Kind::Stopping => Kind::Stopped,
            other => other,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn at_picks_the_right_segment() {
        let path = Path {
            segments: vec![
                PathSegment::new(0.0, 0.0, 0.0, 0.0, 1.0),
                PathSegment::new(1.0, 1.0 / 6.0, 0.5, 1.0, -1.0),
                PathSegment::new(2.0, 1.0, 1.0, 0.0, 0.0),
            ],
            kind: Kind::Slewing,
        };
        assert_eq!(path.at(0.5).jerk, 1.0);
        assert_eq!(path.at(1.0).jerk, -1.0);
        assert_eq!(path.at(1.5).jerk, -1.0);
        assert_eq!(path.at(5.0).velocity, 1.0);
        assert_eq!(path.at(-1.0).jerk, 1.0);
        assert_eq!(path.kind_at(1.0), Kind::Slewing);
        assert_eq!(path.kind_at(2.0), Kind::Tracking);
    }
}
